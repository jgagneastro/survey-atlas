import argparse

from collections import Counter

from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait

import csv

from dataclasses import dataclass

from datetime import datetime

import fcntl

import gzip

from io import BytesIO

from itertools import groupby, islice

import json

import math

from pathlib import Path

import re

import sys

import tarfile

from tempfile import NamedTemporaryFile

from threading import Lock

import time

from urllib.error import HTTPError, URLError

from urllib.parse import urlencode

from urllib.request import Request, urlopen

from astropy.io import fits

import numpy as np

from PIL import Image

from mocaviz.local_unwise import CACHE, PROFILE, PREVIEW_ID, cached_preview

ARCHIVE = "https://unwise.me/cutout_fits"

BANDS = (1, 2)

RELEASES = ("neo1", "neo5", "neo11")

SIZE = 19

MAX_BYTES = 256 * 1024

GEOMETRY = ("CRPIX1", "CRPIX2", "CRVAL1", "CRVAL2", "NAXIS1", "NAXIS2")

CUTOUT_NAME = re.compile(r"unwise-(\d{4}[pm]\d{3})-w([12])-(img|invvar)-m\.fits(?:\.gz)?")

SPECTRAL_PRIORITIES = {0: "good", 1: "good_candidate", 2: "other"}

PRIORITIES = {1: "SUBLIME4", 2: "SUBLIME3C", 3: "MOSHPIT", 4: "SUBLIME2", 5: "CatWISE red movers"}

@dataclass(frozen=True)
class Target:
    key: str
    priority: int
    ra: float
    dec: float
    spectral_priority: int = 2

class Archive:
    def __init__(self, minimum_interval):
        self.minimum_interval = minimum_interval
        self.lock = Lock()
        self.next_request = 0.0

    def pace(self):
        while True:
            with self.lock:
                remaining = self.next_request - time.monotonic()
                if remaining <= 0:
                    self.next_request = time.monotonic() + self.minimum_interval
                    return
            time.sleep(min(remaining, 10))

    def pause(self, seconds):
        with self.lock:
            self.next_request = max(self.next_request, time.monotonic() + seconds)

    def cutout(self, target, release):
        fields = dict(version=release, ra=f"{target.ra:.10f}", dec=f"{target.dec:.10f}",
                      size=SIZE, bands="12", file_img_m="on")
        if release != "neo1":
            fields["file_invvar_m"] = "on"
        request = Request(ARCHIVE + "?" + urlencode(fields),
                          headers={"User-Agent": "Vetting-unWISE-cutout-cache/1.0"})
        for attempt in range(4):
            self.pace()
            try:
                with urlopen(request, timeout=25) as response:
                    payload = response.read(MAX_BYTES + 1)
                if len(payload) > MAX_BYTES:
                    raise ValueError("cutout response too large")
                return payload
            except HTTPError as exc:
                if exc.code not in (408, 425, 429, 500, 502, 503, 504) or attempt == 3:
                    raise
                delay = exc.headers.get("Retry-After", "")
                seconds = int(delay) if delay.isdecimal() else (60 if exc.code in (429, 503) else 5 * (2 ** attempt))
                self.pause(max(seconds, 1))
            except (URLError, TimeoutError, ConnectionError):
                if attempt == 3:
                    raise
                self.pause(5 * (2 ** attempt))

def write_atomic(path, content):
    with NamedTemporaryFile(dir=path.parent, prefix=".preview-", delete=False) as output:
        temp = Path(output.name)
        try:
            output.write(content)
            output.close()
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)

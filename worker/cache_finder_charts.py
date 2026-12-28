import argparse

from concurrent.futures import ThreadPoolExecutor

from contextlib import ExitStack

import csv

from datetime import datetime

import fcntl

from io import BytesIO

from pathlib import Path

import sys

import time

from urllib.error import HTTPError, URLError

from urllib.parse import urlencode, urlsplit

from urllib.request import Request, urlopen

import xml.etree.ElementTree as ET

import numpy as np

from PIL import Image, ImageChops, UnidentifiedImageError

import finder_cache as cache

SIZE=320

PS1="https://ps1images.stsci.edu/cgi-bin/"

DES="https://cutout.linea.org.br/api/sync"

IRSA="https://irsa.ipac.caltech.edu/applications/finderchart/servlet/api"

IMAGE_LIMIT=5*1024**2

TABLE_LIMIT=12*1024**2

class NoCoverage(ValueError):
    pass

class Download:
    def __init__(self,interval):
        self.interval=interval
        self.deadline=time.monotonic()+75
        self.last={}
        self.count=0
        self.nbytes=0
        self.nsc_dr1_missing=False

    def get(self,url,*,limit=IMAGE_LIMIT,timeout=20,missing=False):
        host=urlsplit(url).hostname
        for attempt in range(2):
            now=time.monotonic()
            delay=max(0,self.last.get(host,0)-now)
            remaining=self.deadline-now-delay
            if remaining<1:raise TimeoutError('Optical archive timed out')
            timeout=min(timeout,remaining)
            time.sleep(delay)
            self.last[host]=time.monotonic()+self.interval
            req=Request(url,headers={"User-Agent":"SUBLIME-Vetting-finder-cache/1.0"})
            try:
                self.count+=1
                with urlopen(req,timeout=timeout) as response:
                    raw=response.read(limit+1)
                if len(raw)>limit:
                    raise ValueError("oversize archive response")
                self.nbytes+=len(raw)
                return raw
            except HTTPError as exc:
                if missing and exc.code in (404,204,410):
                    raise NoCoverage("archive image unavailable") from None
                if exc.code in (429,503):
                    retry=exc.headers.get("Retry-After","")
                    self.last[host]=time.monotonic()+(int(retry) if retry.isdecimal() else 60)
                if exc.code not in (408,429,500,502,503,504) or attempt:
                    raise
            except (URLError,TimeoutError,ConnectionError):
                if attempt:
                    raise
                self.last[host]=max(self.last[host],time.monotonic()+3)

    def image(self,url,*,missing=False,timeout=20):
        raw=self.get(url,missing=missing,timeout=timeout)
        with Image.open(BytesIO(raw)) as image:
            if min(image.size)<=20 or max(image.size)>4096:
                raise ValueError("invalid finder image dimensions")
            if "A" in image.getbands() and image.getchannel("A").getbbox() is None:
                raise NoCoverage("empty finder image")
            rgb=image.convert("RGB")
        if not ImageChops.difference(rgb,Image.new("RGB",rgb.size,rgb.getpixel((0,0)))).getbbox():
            raise NoCoverage("empty finder image")
        return rgb

def url(base,**params):
    return base+"?"+urlencode(params)

def ps1(d,ra,dec):
    table=d.get(url(PS1+"ps1filenames.py",ra=ra,dec=dec,filters="grizy"),limit=TABLE_LIMIT).decode()
    lines=table.splitlines()
    if not lines or not {"filter","filename"}.issubset(lines[0].split()):
        raise ValueError("missing PS1 filename table")
    bands={}
    for row in lines[1:]:
        item=dict(zip(lines[0].split(),row.split()))
        if ".fits" in item.get("filename",""):
            bands.setdefault(item.get("filter"),item["filename"])
    return bands

def preview_url(value):
    parts=urlsplit(value)
    if parts.scheme not in ("http","https") or not parts.hostname or not (
            parts.hostname.endswith(".noirlab.edu") or parts.hostname.endswith(".noao.edu")):
        raise ValueError("unrecognized NSC preview host")
    return value if parts.scheme=="https" else parts._replace(scheme="https").geturl()

NSC_MONO = {"siaUrl": "https://datalab.noirlab.edu/sia/nsc_dr2"}
class recipe:
    @staticmethod
    def _sia_query_url(source, *, ra_deg, dec_deg, fov_arcsec):
        size = fov_arcsec / 3600
        return url(source["siaUrl"], POS=f"{ra_deg},{dec_deg}", SIZE=f"{size},{size}", FORMAT="ALL", INTERSECT="OVERLAPS", VERB=2)

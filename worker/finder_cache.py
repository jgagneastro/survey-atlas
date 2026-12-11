from pathlib import Path

from tempfile import NamedTemporaryFile

import json

import math

import os

import time

ROOT = Path(os.environ.get("VETTING_FINDER_CACHE", Path.home() / "Documents/Vetting/Finder Charts"))

FOV_ARCSEC = 50

PRODUCTS = {
    "ps1": {"ps1-izy": "PS1 DR2 IZY", "ps1-irg": "PS1 DR2 IRG"},
    "nsc": {"nsc-dr2": "NSC DR2", "nsc-izy": "NSC DR2 IZY", "nsc-irg": "NSC DR1 IRG"},
    "des": {"des-irg": "DES DR2 IRG", "des-yzi": "DES DR2 YZI"},
    "2mass": {"2mass-color": "2MASS color J/H/K"},
}

LABELS = {label: slug for entries in PRODUCTS.values() for slug,label in entries.items()}

PRODUCT_GROUP = {slug: group for group, entries in PRODUCTS.items() for slug in entries}

def folder(oid):
    return ROOT / "Charts" / f"{oid % 1000:03d}"

def put(file, payload):
    file.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
    with NamedTemporaryFile(dir=file.parent,delete=False) as stream:
        temp=Path(stream.name)
        try:
            stream.write(payload)
            stream.close()
            temp.replace(file)
        finally:
            temp.unlink(missing_ok=True)

"""Bounded, timed downloads shared by finder-chart survey clients."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime
from pathlib import Path
import os
import shutil
import tempfile
import time
from urllib.request import Request, urlopen
from urllib.error import HTTPError


def fetch_bytes(url, *, data=None, timeout=30):
    request = Request(url, data=data, headers={'User-Agent': 'finder_charts/1.0'})
    with urlopen(request, timeout=timeout) as response:
        return response.read()


def download_file(url, filename, *, timeout=30, data=None):
    """Replace a product only after a successful complete download."""
    filename = Path(filename)
    start = time.perf_counter()
    temporary = None
    try:
        for attempt in range(2):
            try:
                response = urlopen(Request(url, data=data, headers={'User-Agent': 'finder_charts/1.0'}), timeout=timeout)
                break
            except HTTPError as error:
                if attempt or error.code not in (429, 502, 503, 504):
                    raise
                print(f'Temporary HTTP {error.code}; retrying {filename.name}', flush=True)
                error.close()
                time.sleep(1)
        with response:
            with tempfile.NamedTemporaryFile(dir=filename.parent, delete=False) as output:
                temporary = output.name
                shutil.copyfileobj(response, output)
        count = os.path.getsize(temporary)
        expected = getattr(response, 'headers', {}).get('Content-Length')
        if expected is not None and count != int(expected):
            raise OSError(f'Incomplete download for {filename}: {count} of {expected} bytes')
        os.replace(temporary, filename)
        print(f'[{datetime.now():%Y-%m-%d %H:%M:%S}] Downloaded {filename.name}: '
              f'{count:,} bytes in {time.perf_counter()-start:.2f} s', flush=True)
        return count
    finally:
        if temporary is not None and os.path.exists(temporary):
            os.unlink(temporary)


def download_many(jobs, *, workers=4):
    """Download independent cutouts; propagate failures rather than use stale files."""
    if not isinstance(workers, int) or not 1 <= workers <= 8:
        raise ValueError('download_workers must be an integer between 1 and 8')
    jobs = list(jobs)
    if not jobs:
        return 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return sum(pool.map(lambda job: download_file(*job), jobs))

"""Small, bounded, public image metadata queries."""
import csv
from io import StringIO
from xml.etree import ElementTree as ET
from urllib.parse import urlencode

from core import fetch


def query(url, **params):
    return url + '?' + urlencode(params)


def csv_rows(raw, column):
    text = raw.decode('utf-8-sig')
    lines = text.splitlines()
    start = next((n for n, line in enumerate(lines)
                  if column.casefold() in line.lstrip('# ').casefold().split(',')), None)
    if start is None:
        raise ValueError('Archive did not return a valid exposure list')
    text = '\n'.join([lines[start].lstrip('# ')] +
                     [line for line in lines[start+1:] if line and not line.lstrip().startswith('#')])
    records = []
    for row in csv.DictReader(StringIO(text)):
        if None in row or None in row.values():
            raise ValueError('Incomplete observation metadata')
        records.append({k.strip().lower(): v.strip() for k, v in row.items()})
    return records


def tap(host, sql, column):
    params = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=' '.join(sql.split()))
    return csv_rows(fetch(host, params, timeout=22, attempts=1), column)


def votable(data):
    doc = ET.fromstring(data)
    for tag in doc.findall('.//{*}INFO'):
        if tag.get('name') == 'QUERY_STATUS' and tag.get('value') == 'ERROR':
            raise ValueError('Image service rejected the footprint query')
    table = doc.find('.//{*}TABLE')
    if table is None:
        raise ValueError('Missing image table')
    fields = [f.get('name').lower() for f in table.findall('{*}FIELD')]
    if table.find('.//{*}TABLEDATA') is None:
        if table.find('{*}DATA') is None or table.get('nrows') == '0':
            return []
        raise ValueError('Unexpected image table encoding')
    return [dict(zip(fields, [(c.text or '').strip() for c in row]))
            for row in table.findall('.//{*}TR')]


def sia_params(field):
    return dict(POS=f'{field.ra},{field.dec}', SIZE=max(.01, field.width * 1.55 / 3600),
                FORMAT='image/fits', VERB=3)

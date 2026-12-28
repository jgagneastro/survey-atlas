import os
import re
import subprocess
from io import StringIO
import csv
import pymysql

from core import fetch

def database_settings():
    keys = ('MOCA_USERNAME','MOCA_PASSWORD','MOCA_DBNAME','MOCA_PORT')
    values={k:os.environ.get(k,'') for k in keys}
    if not values['MOCA_PASSWORD']:
        # LaunchServices does not inherit Terminal's shell environment. Import
        # just the database settings through a private pipe, never to app logs.
        result=subprocess.run(['/bin/zsh','-lic',
            "printf '\\0%s' \"$MOCA_USERNAME\" \"$MOCA_PASSWORD\" \"$MOCA_DBNAME\" \"$MOCA_PORT\""],
            stdout=subprocess.PIPE,stderr=subprocess.DEVNULL,timeout=12)
        fields=result.stdout.split(b'\0')[1:5]
        values.update({k:v.decode().strip() for k,v in zip(keys,fields)})
    if not values['MOCA_USERNAME'] or not values['MOCA_PASSWORD']:
        raise RuntimeError('MOCAdb credentials are missing from your login environment.')
    return dict(host='mocadb.ca',user=values['MOCA_USERNAME'],password=values['MOCA_PASSWORD'],
                database=values['MOCA_DBNAME'] or 'mocadb',port=int(values['MOCA_PORT'] or 3306),
                ssl={'verify_mode':False,'check_hostname':False},connect_timeout=9,read_timeout=18,
                charset='utf8mb4',cursorclass=pymysql.cursors.DictCursor)

def simbad(name):
    literal=name.replace("'","''")
    sql=("SELECT TOP 1 b.main_id,b.ra,b.dec FROM basic AS b JOIN ident AS i ON b.oid=i.oidref "
         f"WHERE i.id='{literal}'")
    raw=fetch('https://simbad.idia.ac.za/simbad/sim-tap/sync',
              {'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':sql})
    rows=csv.DictReader(StringIO(raw.decode('utf-8-sig')))
    if not rows.fieldnames or 'main_id' not in rows.fieldnames:
        raise RuntimeError('The SIMBAD IDIA mirror returned an invalid response.')
    row=next(rows,None)
    if not row: raise ValueError('No object with that name in MOCAdb or SIMBAD IDIA.')
    return dict(name=row['main_id'],ra=float(row['ra']),dec=float(row['dec']),origin='SIMBAD · IDIA',oid=None,epoch=None)

def resolve(name):
    name=' '.join(name.split())
    if not name or len(name)>160: raise ValueError('Enter an object name or a MOCAdb OID.')
    oid=re.fullmatch(r'(?:(?:mocadb\s+)?oid\s*[:#]?\s*|moca\s+)?(\d+)',name,re.I)
    columns='SELECT o.moca_oid AS oid,o.designation AS name,o.ra,o.dec FROM moca_objects o '
    settings = database_settings()
    # The public view omits the ignored column.
    active = '' if settings['database'] == 'mocadb' else ' AND o.ignored=0'
    with pymysql.connect(**settings) as db, db.cursor() as cur:
        cur.execute('START TRANSACTION READ ONLY')
        if oid:
            cur.execute(columns+'WHERE o.moca_oid=%s'+active,(oid[1],))
            row=cur.fetchone()
        else:
            cur.execute(columns+'JOIN mechanics_all_designations d USING(moca_oid) WHERE d.designation=%s'+active+' ORDER BY o.moca_oid LIMIT 1',(name,))
            row=cur.fetchone()
            if row is None:
                cur.execute(columns+'WHERE (o.designation=%s OR o.simbad_id=%s OR o.moca_designation=%s)'+active+' ORDER BY o.moca_oid LIMIT 1',
                            (name,name,re.sub(r'^MOCA\s+','',name,flags=re.I)))
                row=cur.fetchone()
        if row:
            cur.execute('SELECT measurement_epoch_yr AS epoch FROM data_equatorial_coordinates WHERE moca_oid=%s AND ignored=0 AND ABS(ra-%s)<1e-7 AND ABS(`dec`-%s)<1e-7 ORDER BY adopt_as_reference DESC, measurement_epoch_yr IS NULL,id LIMIT 1',
                        (row['oid'],row['ra'],row['dec']))
            epoch=(cur.fetchone() or {}).get('epoch')
            motion={}
            if epoch is not None:
                try:
                    cur.execute('SELECT pmra_masyr AS pmra,pmdec_masyr AS pmdec FROM data_proper_motions '
                                'WHERE moca_oid=%s AND adopted=1'+(' AND ignored=0' if active else '')+' LIMIT 1',(row['oid'],))
                    motion=cur.fetchone() or {}
                except pymysql.MySQLError as exc:
                    # An older read-only view may omit the motion table.
                    if exc.args[0] not in (1142,1146):raise
            return {**row, 'origin':'MOCAdb','epoch':epoch,
                    **{k:float(v) for k,v in motion.items() if v is not None}}
    if oid or re.match(r'^(SUBLIME|MOSHPIT|SMDET|STRUM)\b|^SUBLIME\d',name,re.I):
        raise ValueError('No active MOCAdb object with that identifier.')
    return simbad(name)

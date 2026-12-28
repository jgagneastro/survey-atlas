"""Offline detector, discovery, cache, registration and playback checks."""
from contextlib import redirect_stdout
from dataclasses import replace
from io import BytesIO, StringIO
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from urllib.parse import parse_qs, urlsplit

from astropy.io import fits
import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'worker'))
import archive_tables
import archives
import core
import details
import filters
import layers
import missions
import observations as obs
import range_cutout
import resolver
import surveys
import widefield
with redirect_stdout(StringIO()):
    import worker


def visit(day, band='J', **changes):
    return replace(obs.Visit('ukidss-las', 'UKIDSS LAS', band, day, day + .001,
                             str(day), 'WFCAM', ()), **changes)


def synthetic(v):
    rng = np.random.default_rng(int(v.start))
    y, x = np.indices((200, 200))
    a = rng.normal(0, 1, x.shape)
    for cx, cy in [(35, 30), (166, 139), (65, 148), (60, 62), (102, 37), (158, 39)]:
        a += 90*np.exp(-((x-cx)**2 + (y-cy)**2)/7)
    a += 80*np.exp(-((x-95-(v.start-50000)/500)**2 + (y-100)**2)/9)
    return a.astype('float32')


def image(data, ra=60, dec=12, date=50000, band='J', name='SCI'):
    h = fits.ImageHDU(data, name=name)
    h.header.update(CTYPE1='RA---TAN', CTYPE2='DEC--TAN', CRVAL1=ra, CRVAL2=dec,
                    CRPIX1=100.5, CRPIX2=100.5, CDELT1=-.25/3600, CDELT2=.25/3600,
                    CUNIT1='degree', CUNIT2='degree', FILTER=band)
    h.header['MJD-OBS'] = date
    return h


def raw(*hdus):
    buf = BytesIO()
    fits.HDUList([fits.PrimaryHDU(), *hdus]).writeto(buf)
    return buf.getvalue()


class VisitTests(unittest.TestCase):
    def setUp(self):
        self.temp = TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.f = core.Field(dict(ra=60., dec=12., oid=None), Path(self.temp.name))

    def test_scale_and_band_families(self):
        self.assertAlmostEqual(layers.scale_arcsec(dict(hips_pixel_scale=.229,
                               hips_order=10, hips_tile_width=512)), .403, places=2)
        self.assertGreater(layers.scale_arcsec(dict(hips_order=4)), 8)
        ids = ['CDS/P/OMM/omm', 'CDS/P/2MASS6X/K', 'CDS/P/DENIS/I', 'CDS/P/VISTA/VIKING/K',
               'wfau.roe.ac.uk/P/UKIDSS/GCS/K2', 'wfau.roe.ac.uk/P/UKIDSS/LAS/J2']
        rows = [dict(ID=i, hips_order=10) for i in ids]
        rows.append(dict(ID='CDS/P/Skymapper/DR4/color', hips_order=10, hips_pixel_scale=.229,
                         dataproduct_subtype='color'))
        with patch.object(surveys, 'fetch', return_value=json.dumps(rows).encode()):
            doc = surveys.registry(self.f)
        self.assertEqual(set(doc['bands']), {'cpapir', 'denis', '2mass6x', 'viking', 'ukidss-gcs', 'ukidss-las'})
        self.assertEqual(doc['bands']['viking'], {'Ks': ids[3]})
        self.assertEqual(doc['bands']['ukidss-gcs'], {'K2': ids[4]})
        self.assertEqual(doc['colours'][0][0], 'skymapper')
        self.assertFalse(filters.ids('VOXASTRO/P/UKIDSS/JHK/color'))

    def test_independence(self):
        a = visit(50000)
        b = visit(53000)
        for invalid in [replace(b, uid=a.uid), replace(b, band='K'), replace(b, channel='different'),
                        replace(b, kind='coadd'), replace(b, kind='nightly stack'),
                        replace(b, end=b.start+3), replace(b, start=None), visit(50000.05)]:
            self.assertFalse(obs.pairs([a, invalid]))
        self.assertEqual(obs.pairs([b, a])[0], (a, b))

    def test_chips_filters_dates_and_cube(self):
        a = synthetic(visit(50000))
        hdus = raw(image(a, ra=59), image(a*3, name='DQ'), image(a))
        result = obs.science(hdus, self.f.sky, visit(50000))
        np.testing.assert_allclose(result[1:-1,1:-1], a[::-1][1:-1,1:-1], atol=.001)
        with self.assertRaises(core.NoImage):
            obs.science(raw(image(a, band='K')), self.f.sky, visit(50000))
        with self.assertRaises(core.NoImage):
            obs.science(raw(image(a, date=51000)), self.f.sky, visit(50000))
        cube = raw(image(np.stack([a, a*3])))
        with self.assertRaises(core.NoImage):
            obs.science(cube, self.f.sky, visit(50000))
        plane = obs.science(cube, self.f.sky, visit(50000, key='wircam'))
        np.testing.assert_array_equal(result, plane)

    def test_holes_and_duplicate_images(self):
        a = synthetic(visit(50000))
        for blank in (np.zeros_like(a), np.full_like(a, np.nan)):
            with self.assertRaises(core.NoImage):
                obs.validate(blank)
        with self.assertRaises(core.NoImage):
            obs.aligned(self.f, [visit(50000), visit(55000)], [a, a.copy()])
        a[96:104, 96:104] = np.nan
        with self.assertRaises(core.NoImage):
            obs.validate(a)

    def test_pair_tries_alternates_and_preserves_motion(self):
        def get(field, row):
            if row.start == 49000:
                raise core.NoImage('bad chip')
            return synthetic(row)
        pair = obs.comparison(self.f, [visit(n) for n in [49000, 50000, 52500, 55000]], loader=get)
        self.assertEqual(pair['epochs'], [core.iso(50000), core.iso(55000)])
        self.assertIn('field stars', pair['note'])
        with Image.open(pair['path']) as im:
            self.assertEqual(im.n_frames, 2)
            peaks = []
            for i in range(2):
                im.seek(i)
                strip = np.asarray(im.convert('L'))[97:104, 88:113]
                peaks.append(np.argmax(strip.sum(axis=0)))
            self.assertGreater(peaks[1]-peaks[0], 6)
        self.assertEqual(pair['marker'], [.5,.5])
        still = obs.comparison(self.f, [visit(50000), visit(52000, 'K')], loader=get)
        self.assertGreater(worker.preference(pair), worker.preference(still))

    def test_long_timeline_and_display(self):
        rows = [visit(n) for n in range(50000, 55001, 500)]
        loader = lambda field, row: synthetic(row)
        first = obs.comparison(self.f, rows, loader=loader)
        card = obs.timeline(self.f, rows, first, loader=loader)
        self.assertEqual(len(card['epochs']), 6)
        self.assertEqual(card['epochs'][::5], first['epochs'])
        self.assertEqual(card['epochs'], sorted(set(card['epochs'])))
        with Image.open(card['path']) as im:
            self.assertEqual(im.n_frames, 6)
            for i in range(im.n_frames):
                im.seek(i)
                im.load()
        self.assertEqual(card['scaling'], core.display_scale.VERSION)

    def test_resolved_motion_uses_the_correct_table(self):
        settings = dict(database='mocadb_private_tables')
        with patch.object(resolver,'database_settings',return_value=settings), \
             patch.object(resolver.pymysql,'connect') as connect:
            cursor=connect.return_value.__enter__.return_value.cursor.return_value.__enter__.return_value
            cursor.fetchone.side_effect=[dict(oid=234,name='Test',ra=60.,dec=12.),dict(epoch=2016.),
                                         dict(pmra=250.,pmdec=-150.)]
            result=resolver.resolve('234')
            sql=cursor.execute.call_args.args[0]
            self.assertIn('FROM data_proper_motions',sql)
            self.assertNotIn('o.ignored',sql)
            self.assertIn('adopted=1',sql)
            self.assertIn('ignored=0',sql)
            self.assertEqual((result['pmra'],result['pmdec'],result['epoch']),(250.,-150.,2016.))

    def test_motion_exclusion(self):
        self.f.target.update(pmra=2000., pmdec=1000., epoch=2000.)
        np.testing.assert_allclose(obs.track(self.f, 51544.5+365.25), [-8,-4])
        a, b = visit(50000), visit(58000)
        with self.assertRaisesRegex(core.NoImage, 'Increase the radius'):
            obs.aligned(self.f, [a,b], [synthetic(a), synthetic(b)])

    def test_readable_cache_and_bad_host(self):
        rows = [visit(50000), visit(55000)]
        self.assertEqual(obs.index(self.f,'wsa',lambda _:rows,False), ['ukidss-las'])
        obs.index(self.f,'wsa',lambda _: self.fail('cached index requested again'),False)
        self.assertEqual(obs.read_rows(self.f,'ukidss-las'), rows)
        with self.assertRaises(ValueError):
            obs.pixels(self.f,replace(rows[0],urls=('http://localhost:8080/',)))
        for row in rows:
            path = obs.plane_path(self.f, row)
            path.parent.mkdir(exist_ok=True)
            np.save(path,synthetic(row))
        card = obs.comparison(self.f, rows)
        with patch.object(obs, 'fetch', side_effect=AssertionError('unexpected network')):
            issues = details.load_details(self.f, card, self.fail)
            self.assertEqual(issues, [])

    def test_cropped_detector_numbers_and_clipped_edges(self):
        args = (self.f, 'djoser:/disk03/wsa/ingest/fits/w20051013_00021.fit', 333, 2, 'J')
        url = widefield.cutout(*args, 1000, 900, 2048, 2048, .4, 'UHSDR3')
        q = parse_qs(urlsplit(url).query)
        self.assertEqual(q['extNo'], ['1'])
        self.assertEqual(q['file'], ['/disk03/wsa/ingest/fits/w20051013_00021.fit'])
        self.assertIsNone(widefield.cutout(*args, 1, 900, 2048, 2048, .4, 'UHSDR3'))
        self.assertNotEqual(url, widefield.cutout(*args, 1000, 900, 2048, 2048, .4, 'UHSDR3'))

    def test_archive_error_and_empty_are_distinct(self):
        self.assertEqual(archive_tables.votable('<VOTABLE><TABLE/></VOTABLE>'), [])
        with self.assertRaises(ValueError):
            archive_tables.votable('<VOTABLE><INFO name="QUERY_STATUS" value="ERROR"/></VOTABLE>')
        with self.assertRaises(ValueError):
            archive_tables.csv_rows(b'<html>wait</html>', 'image_id')

    def test_cadc_release_and_metadata(self):
        row = dict(instrument_name='CPAPIR', energy_bandpassname='CH4', collection='OMM',
                   telescope_name='CTIO-1.5m', uri='cadc:OMM/C050816_0474_SCI.fits', productid='C050816_0474_SCI',
                   calibrationlevel='1', time_bounds_lower='53599.3769', time_bounds_upper='53599.3771',
                   contentlength='16799040')
        with patch.object(archives,'tap',return_value=[row]) as request:
            item, = archives.cadc(self.f, omm=True)
            self.assertIn('p.dataRelease<',request.call_args.args[1])
            self.assertIn('CTIO-1.5m',item.credit)
            self.assertEqual(item.band,'CH4')
            self.assertIn('/data/pub/OMM/',item.urls[0])

    def test_cadc_strips_match_full_frame(self):
        h = image(np.arange(500*500, dtype='float32').reshape(500,500))
        h.header.update(CUNIT1='deg', CUNIT2='deg', CRPIX1=250.5, CRPIX2=250.5)
        full = fits.PrimaryHDU(h.data,h.header)
        stream = BytesIO()
        full.writeto(stream)
        payload = stream.getvalue()
        def strip(url,start,end,timeout):
            return payload[start:end+1]
        with patch.object(range_cutout,'read_range',side_effect=strip),redirect_stdout(StringIO()):
            part = range_cutout.remote_fits_cutout('test',60,12,1.2,compact=True)
        subset = BytesIO()
        part.writeto(subset)
        v = visit(50000,key='cpapir')
        np.testing.assert_allclose(obs.science(payload,self.f.sky,v),
                                   obs.science(subset.getvalue(),self.f.sky,v),atol=.001)
        self.assertLess(part.header['RANGEBYT'],len(payload))

    def test_retry_on_partial_failure(self):
        def loader(field, row):
            if row.start < 52000:
                raise TimeoutError()
            return synthetic(row)
        still = obs.comparison(self.f, [visit(50000),visit(53000)], loader=loader)
        self.assertIn('visit_issue',still)
        self.assertEqual(still['epochs'],[core.iso(53000)])

    def test_replay_suppresses_still_downgrade(self):
        pair=obs.comparison(self.f,[visit(50000),visit(53000)],loader=lambda _,v:synthetic(v))
        static=obs.comparison(self.f,[visit(50000)],loader=lambda _,v:synthetic(v))
        allkeys = list(surveys.VIEWER) + ['2mass','dss','sdss','spitzer','optical','ps1-visits-v2',
                   'nsc-visits-v2','uhs','ukidss','vhs','unwise','spherex-mosaic','spherex-visits-v2',
                   'ztf-mosaic','ztf-visits-v2','euclid-v2']
        core.put_json(self.f.folder/'gallery.json',dict(cards={'ukidss-las':pair},
                      checks={k:dict(at=worker.time.time(),status='empty') for k in allkeys}))
        with patch.object(worker,'event'), patch.object(worker,'rubin_card',return_value=None), \
             patch.object(worker.archives,'searches',return_value=[]), \
             patch.object(surveys,'registered',return_value=None), patch.object(surveys,'local_still',return_value=None), \
             patch.object(surveys,'cached_unwise',return_value=None), \
             patch.object(surveys,'registry',return_value=dict(colours=[],bands={'ukidss-las':{'J1':'test'}})), \
             patch.object(layers,'preview',return_value=static):
            worker.view(self.f,False)
        doc=core.get_json(self.f.folder/'gallery.json')
        self.assertEqual(doc['cards']['ukidss-las']['epochs'],pair['epochs'])

    def test_preserve_euclid_vis(self):
        rows = [dict(access_url='https://irsa.ipac.caltech.edu/ibe/data/euclid/dr1/BGSUB-MOSAIC-'+b,
                     s_ra=60, s_dec=12, t_min=60000, t_max=60001) for b in ('H','J','Y','VIS')]
        folder = self.f.folder/'euclid'
        folder.mkdir()
        for b in ('H','J','Y','VIS'):
            (folder/(b+'.fits')).write_bytes(raw(image(synthetic(visit(50000)))))
        with patch.object(missions,'sia',return_value=rows):
            card = missions.euclid(self.f)
        self.assertEqual(card['bands'],'H / J / Y')
        parts = []
        details.load_details(self.f,card,parts.append)
        self.assertEqual({x['bands'] for x in parts},{'H','J','Y','VIS'})


if __name__ == '__main__':
    unittest.main()

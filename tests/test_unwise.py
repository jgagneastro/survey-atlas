"""Offline checks for shared display limits, cache migration and gallery replay."""
from contextlib import redirect_stdout
from hashlib import sha256
from io import StringIO
from pathlib import Path
import sys
import tempfile
import time
import unittest
from unittest.mock import patch

import numpy as np
from astropy.visualization import ZScaleInterval
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'worker'))
import core
import gaia_registration as gaia
import details
import registered_blink as blink
import surveys
import unwise_stretch as stretch
with redirect_stdout(StringIO()):
    import worker


class StretchTests(unittest.TestCase):
    def test_corner_and_zscale_bounds(self):
        data = np.zeros((2, 2, 19, 19))
        data[:, 0, 8:11, 8:11] = 25.
        data[:, 1, 8:11, 8:11] = 100.
        data[:, :, 0, 0] = 1e8
        for zhigh, expected in [(1, 60), (80, 80), (1e9, 100)]:
            with self.subTest(zhigh=zhigh), patch.object(
                    ZScaleInterval, 'get_limits', return_value=(-1., zhigh)) as fit:
                levels, _, meta = stretch.display_levels(data)
                fit.assert_called_once()
                self.assertEqual(fit.call_args.args[0].size, data.size)
                self.assertEqual(meta['high'], expected)
                self.assertAlmostEqual(meta['low'], -.2*expected)
                signal = levels[:, :, 9, 9] - levels[:, :, 2, 2]
                np.testing.assert_allclose(signal[:, 1], 4*signal[:, 0])

    def test_additive_sky_and_noise_floor(self):
        data = np.random.default_rng(9).normal(size=(2, 2, 19, 19))
        with patch.object(ZScaleInterval, 'get_limits', return_value=(-1., .01)):
            levels, _, meta = stretch.display_levels(data)
            shifted = stretch.display_levels(data + np.arange(4).reshape(2, 2, 1, 1)*50)[0]
            self.assertAlmostEqual(meta['high'], 4*meta['noise'])
            np.testing.assert_allclose(levels, shifted, atol=1e-12)

    def test_detail_cutout_keeps_blink_scale_when_edges_differ(self):
        data = np.random.default_rng(51).normal(size=(2, 2, 19, 19))
        levels, _, reference = stretch.display_levels(data)
        data[:, :, :2] += 100
        with patch.object(ZScaleInterval, 'get_limits', side_effect=AssertionError):
            details, _, _ = stretch.display_levels(data, reference)
        np.testing.assert_array_equal(details[:, :, 2:], levels[:, :, 2:])

    def test_coverage_and_valid_native_sizes(self):
        for n in (5, 7, 19, 89):
            data = np.random.default_rng(n).normal(size=(2, 2, n, n))
            data[0, 1, 0, 0] = np.nan
            levels, valid, _ = stretch.display_levels(data)
            frames = stretch.color_frames(levels, valid)
            self.assertEqual(frames[0].getpixel((0, 0)), (54, 44, 64))
            for im in frames:
                core.inspect_image(im)
            data[1, 0, n//2, n//2] = np.nan
            with self.assertRaises(ValueError):
                stretch.display_levels(data)


class CacheTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.home = Path(temp.name)
        self.field = core.Field(dict(oid=123, ra=45., dec=30.), self.home)
        self.levels, self.valid, self.meta = stretch.display_levels(
            np.random.default_rng(42).normal(size=(2, 2, 19, 19)))
        self.gif, _ = blink.encode(stretch.color_frames(self.levels, self.valid))
        self.dates = [[55100, 56000], [58500, 60300]]
        self.reg = dict(version=gaia.VERSION, tile="0450p300", mjds=self.dates,
                        applied_shift_xy_pixels=np.zeros((2,2,2)).tolist(),
                        displacement_uncertainty_mas=[10., 20.], reference_count=14)
        self.card = core.media(self.field, 'unwise', 'unWISE', 'W1 / W2', ['A','B'],
                               'unWISE', self.gif, width=self.field.unwise_width, stretch=self.meta)

        self.card.update(tile=self.reg['tile'],registration=self.reg)

    def test_vetting_version_and_checksum(self):
        folder = self.home / 'Documents/Vetting/unWISE/GIFs'
        core.write(folder/'123.gif', self.gif)
        doc = dict(profile='unwise-neo1-neo5-neo11-50as-v1', mjds=self.dates,
                   wcs=dict(CRPIX1=10., CRPIX2=10., CRVAL1=45., CRVAL2=30., NAXIS1=19, NAXIS2=19),
                   gif_sha256=sha256(self.gif).hexdigest())
        with patch.object(Path, 'home', return_value=self.home):
            for old in (None, dict(self.meta, mode='center')):
                core.put_json(folder/'123.json', dict(doc, stretch=old))
                self.assertIsNone(surveys.cached_unwise(self.field))
            core.put_json(folder/'123.json', dict(doc, stretch=self.meta))
            self.assertIsNone(surveys.cached_unwise(self.field))
            for broken in (dict(self.reg, tile='0450p301'), dict(self.reg,reference_count=4),
                           dict(self.reg, mjds=[[0,1],[1,2]]),
                           dict(self.reg, applied_shift_xy_pixels=[0.1])):
                core.put_json(folder/'123.json', dict(doc, stretch=self.meta,
                              tile=self.reg['tile'], registration=broken))
                self.assertIsNone(surveys.cached_unwise(self.field))
            core.put_json(folder/'123.json', dict(doc, stretch=self.meta,
                          tile=self.reg['tile'], registration=self.reg))
            fresh = surveys.cached_unwise(self.field)
            self.assertEqual(fresh['native_grid'],doc['wcs'])
            self.assertEqual(fresh['registration'],self.reg)
            self.assertEqual(Path(fresh['path']).read_bytes(), self.gif)
            self.assertEqual(fresh['scaling'], stretch.SCALING)
            core.write(folder/'123.gif', self.gif + b'x')
            self.assertIsNone(surveys.cached_unwise(self.field))

    def test_band_views_keep_exact_joint_levels(self):
        panels = []
        self.card['marker'] = [.48, .52]
        selected = ('tile', self.dates, None, self.levels, self.valid, self.meta)
        with patch.object(blink, 'fetch_bundles', return_value=[]), \
             patch.object(blink, 'select_tile', return_value=selected) as select, \
             patch.object(core.display_scale, 'normalize', side_effect=AssertionError):
            self.assertEqual(details.load_details(self.field, self.card, panels.append), [])
        self.assertEqual(len(panels), 4)
        self.assertEqual(select.call_args.kwargs['registration'],self.reg)
        self.assertTrue(all(p['marker']==[.48,.52] for p in panels))
        for item, plane in zip(panels, self.levels.reshape(4, 19, 19)):
            with Image.open(item['path']) as image:
                np.testing.assert_array_equal(np.asarray(image), np.rint(255*plane))
            self.assertEqual(item['stretch'], self.meta)

    def test_gallery_migrates_once_then_replays(self):
        keys = list(surveys.VIEWER) + [
            '2mass','dss','sdss','spitzer','optical','ps1-visits-v2','nsc-visits-v2','uhs','ukidss',
            'vhs','unwise','spherex-mosaic','spherex-visits-v2','ztf-mosaic','ztf-visits-v2','euclid-v2']
        checks = {k: dict(status='empty', at=time.time()) for k in keys}
        old = dict(self.card, registration=None)
        core.put_json(self.home/'gallery.json', dict(cards={'unwise': old}, checks=checks))
        core.put_json(self.home/'footprints-v2.json', dict(colours=[],bands={}))
        with patch.object(worker.archives, 'searches', return_value=[]), \
             patch.object(worker, 'event'), patch.object(worker, 'adjusted', side_effect=AssertionError), \
             patch.object(surveys, 'registered', return_value=None), \
             patch.object(surveys, 'local_still', return_value=None), \
             patch.object(surveys, 'cached_unwise', return_value=None), \
             patch.object(surveys, 'unwise', return_value=self.card) as build:
            worker.view(self.field, False)
            worker.view(self.field, False)
            build.assert_called_once_with(self.field)
        saved = core.get_json(self.home/'gallery.json')['cards']['unwise']
        self.assertEqual(saved['scaling'], stretch.SCALING)
        self.assertEqual((self.home/'media'/saved['path']).read_bytes(), self.gif)

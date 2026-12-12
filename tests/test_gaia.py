"""Offline tests of the registration convention, cache scope and quality cuts."""
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import json
import sys
import unittest
from unittest.mock import patch

import numpy as np
from astropy.io import fits

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "worker"))
import gaia_registration as gaia
import registered_blink as blink


class RegistrationTests(unittest.TestCase):
    def setUp(self):
        self.tile = "0000p000"
        self.dates = [[55200, 56000], [58300, 60400]]
        self.residual = np.array([[[.10, -.06], [.08, .02]],
                                  [[-.03, .05], [.07, -.12]]])
        stars = [[.02+i*.005, 0., self.residual.tolist()] for i in range(12)]
        stars.append([359.999, 0., (self.residual+1).tolist()])
        self.field = dict(version=gaia.VERSION, tile=self.tile, center=[0., 0.],
                          mjds=self.dates, stars=stars)
        self.reg = gaia.estimate(self.field, 0., 0.)

    def test_reexclude_on_cache_hit_and_reject_distant_or_stale_patch(self):
        self.assertEqual(self.reg["reference_count"], 12)
        np.testing.assert_allclose(self.reg["applied_shift_xy_pixels"], -self.residual)
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            gaia.save(root/self.tile/"0.0_0.0.json", json.dumps(self.field).encode())
            def cached(ra, dates=self.dates):
                return gaia.cached([root], self.tile, ra, 0., dates)
            self.assertEqual(cached(359.999)["reference_count"], 12)
            self.assertEqual(cached(.025)["reference_count"], 10)
            self.assertIsNone(cached(1.))
            self.assertIsNone(cached(.03, [[0, 1], [2, 3]]))
            self.assertIsNone(gaia.cached([root], "1000p000", 0., 0., self.dates))

    def test_sparse_unstable_and_excessive_offsets(self):
        with self.assertRaises(gaia.Unavailable):
            gaia.estimate(dict(self.field, stars=self.field["stars"][:9]), 0., 0.)
        for residuals in (np.ones((12,2,2,2))*.36,
                          np.random.default_rng(2).normal(0,.18,(12,2,2,2))):
            stars = [[.03+i*.01, 0., r.tolist()] for i,r in enumerate(residuals)]
            with self.assertRaises(gaia.Unavailable):
                gaia.estimate(dict(self.field, stars=stars), 0., 0.)

    def test_subpixel_sign_and_sky_grid(self):
        y,x = np.indices((33,33),dtype=float)
        # A real mover advances half a pixel between epochs. Preserve that signal.
        scenes = np.empty((2,2,33,33))
        for i,b in np.ndindex(2,2):
            dx,dy = self.residual[i,b]
            scenes[i,b] = np.exp(-((x-16-.5*i-dx)**2+(y-16-dy)**2)/3)
        aligned = gaia.resample(scenes,x[5:-5,5:-5],y[5:-5,5:-5],self.reg)
        for i,b in np.ndindex(2,2):
            image = aligned[i,b]
            cy,cx = (np.indices(image.shape)*image).sum(axis=(1,2))/image.sum()
            np.testing.assert_allclose([cx,cy],[11+.5*i,11],atol=.001)

    def test_crop_keeps_flipped_native_wcs_and_requires_real_padding(self):
        y,x = np.indices((36,34),dtype=float)
        flux = np.broadcast_to(x+100*y,(2,2,*x.shape))
        header = dict(NAXIS1=34,NAXIS2=36,CRPIX1=123.,CRPIX2=234.,CRVAL1=1.,CRVAL2=2.)
        groups = [{(1,"img"): SimpleNamespace(header=header)}]
        old = dict(header,NAXIS1=19,NAXIS2=19,CRPIX1=116.,CRPIX2=225.)
        reg = dict(self.reg,applied_shift_xy_pixels=np.zeros((2,2,2)).tolist())
        result,_ = gaia.project(groups,lambda *_:(flux,self.dates),reg,wcs=old)
        np.testing.assert_allclose(result,flux[...,8:27,7:26],atol=1e-9)
        with self.assertRaises(gaia.Unavailable):
            gaia.project(groups,lambda *_:(flux,self.dates),reg,wcs=dict(old,CRPIX1=119.))

    def test_projection_removes_coadd_epoch_and_aligns_all_four_images(self):
        n = 39
        y,x = np.indices((n,n),dtype=float)
        groups = []
        for release,(start,stop) in enumerate([(55200,56000),(56000,58300),(58300,60400)]):
            header = fits.Header(dict(NAXIS=2,NAXIS1=n,NAXIS2=n,EPOCH=-1,CTYPE1='RA---TAN',
                                      CTYPE2='DEC--TAN',CRPIX1=20.,CRPIX2=20.,CRVAL1=0.,CRVAL2=0.,
                                      CDELT1=-2.75/3600,CDELT2=2.75/3600,MJDMIN=start,MJDMAX=stop))
            planes = {}
            for band in (1,2):
                dx,dy = self.residual[int(release>0),band-1]
                img = np.exp(-((x-19-dx)**2+(y-19-dy)**2)/3)
                planes[band,'img'] = blink.Plane(img[::-1],header)
                planes[band,'invvar'] = blink.Plane(np.ones_like(x)*(release+1),header)
            groups.append({self.tile:planes})
        with patch.object(gaia,"solution",return_value=self.reg):
            # Use the actual projection on all four planes.
            sky = blink.grid(0.,0.,19)
            data,_ = gaia.project([r[self.tile] for r in groups],blink.sample_tile,self.reg,sky=sky)
            self.assertTrue(np.all(data[:,:,9,9]>.999))
            self.assertEqual(blink.select_tile(groups,0.,0.,19,registration=self.reg)[0],self.tile)
        with patch.object(gaia,"solution",side_effect=gaia.Unavailable("too few references")):
            with self.assertRaises(gaia.Unavailable):
                blink.render(groups,0.,0.,19,cache=Path("unused"))
            _, meta = blink.render(groups,0.,0.,19,cache=Path("unused"),allow_native=True)
            self.assertIsNone(meta["registration"])

"""Local-only reader tests. No database, network or stored science products."""
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'worker'))
from mocaviz.rubin_public import matches, read_comparison


class RubinTests(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.folder = self.root / '007' / '7'
        self.folder.mkdir(parents=True)
        stream = BytesIO()
        first, second = [Image.new('RGB', (400,400), c) for c in ('red','blue')]
        first.save(stream, format="GIF", save_all=True, append_images=[second], duration=850, loop=0)
        data = stream.getvalue()
        sha = sha256(data).hexdigest()
        self.image = self.folder / ('rubin-zi-' + sha[:16] + '.gif')
        self.image.write_bytes(data)
        self.meta = dict(target_id="7", frames=["template","science"], file=self.image.name,
                         product="template-science", width_arcsec=4, bands="zi", sha256=sha,
                         center_deg=[0,0], target_anchor_deg=[359.999,0], review='check association',
                         filters=[dict(band=b, utc='2026-10-31T00:00:00',expected_deg=[.0001,0]) for b in 'zi'])
        self.save()

    def save(self):
        (self.folder / 'review.json').write_text(json.dumps(self.meta))

    def test_marker_and_anchor(self):
        item, path = read_comparison(7, self.root)
        self.assertEqual(path,self.image)
        self.assertTrue(matches(item,359.999,0))
        self.assertFalse(matches(item,15,60))
        self.assertAlmostEqual(item["marker"][0],.41)
        self.assertEqual(item["epochs"],["Template (undated)", "2026-10-31"])
        self.assertTrue(item["candidate"])

    def test_catalog_position_bound_to_id_and_reference(self):
        path = self.root / "app_positions.json"
        record = dict(adopted=self.meta["target_anchor_deg"], catalog=[359.997,0])
        for key, position, valid in [("8",359.999,False),("7",359.998,False),("7",359.999,True)]:
            record["adopted"] = [position,0]
            path.write_text(json.dumps({key:record}))
            chart, _ = read_comparison(7,self.root)
            self.assertEqual(matches(chart,359.997,0),valid)
            self.assertFalse(matches(chart,359.98,0))
            self.assertAlmostEqual(chart["marker"][0],.41)

    def test_bad_product(self):
        self.assertIsNone(read_comparison('../7', self.root))
        self.meta['file'] = '../'+self.image.name
        self.save()
        self.assertIsNone(read_comparison(7, self.root))
        self.meta['file'] = self.image.name
        self.save()
        self.image.write_bytes(b'broken')
        self.assertIsNone(read_comparison(7, self.root))

    def test_wrong_identity_or_grid(self):
        for key, value in [('target_id','8'),('width_arcsec',50),('bands','rg'),('frames',['a','b'])]:
            original=self.meta[key]
            self.meta[key]=value
            self.save()
            self.assertIsNone(read_comparison(7,self.root))
            self.meta[key]=original

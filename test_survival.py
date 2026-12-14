import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from cohorts import FULL, endpoint, prepare, read
from validate import calibration, concordance, estimate, fit, truncate


class TestEndpoints(unittest.TestCase):
    def test_late_death(self):
        x = pd.DataFrame(dict(recur=[0, 1, 0], death=[1, 1, 1], rtime=[50, 80, 90], dtime=[100, 110, 90]))
        time, event = endpoint(x)
        self.assertEqual(time.tolist(), [50, 80, 90])
        self.assertEqual(event.tolist(), [0, 1, 1])
        self.assertEqual(endpoint(x, True)[0].tolist(), [100, 80, 90])

    def test_three_year_boundary(self):
        x = pd.DataFrame(dict(days=[1094, 1095, 1096], event=[1, 1, 1]))
        self.assertEqual(truncate(x).event.tolist(), [1, 1, 0])
        self.assertEqual(truncate(x).days.max(), 1095)

    def test_tumour_size_boundaries(self):
        x = pd.DataFrame(dict(age=50, nodes=1, size=[20, 21, 50, 51], er=0, pgr=0, rfstime=1, status=0))
        out = prepare(x, "gbsg")
        self.assertEqual(out.size_mid.tolist(), [0, 1, 1, 0])
        self.assertEqual(out.size_large.tolist(), [0, 0, 0, 1])

    def test_invalid_event(self):
        x = pd.DataFrame(dict(age=[50], nodes=1, size=10, er=0, pgr=0, rfstime=1, status=2))
        with self.assertRaises(ValueError):
            prepare(x, "gbsg")

    def test_corrupt_cache(self):
        with TemporaryDirectory() as folder:
            (Path(folder) / "gbsg.csv").write_text("bad")
            with self.assertRaisesRegex(ValueError, "checksum"):
                read("gbsg", Path(folder))

    def test_censoring(self):
        x = pd.DataFrame(dict(days=[1, 2, 1500], event=[0, 1, 0]))
        result = calibration(x, np.zeros(3), 0)
        self.assertAlmostEqual(result.observed.iloc[0], .5)

    def test_concordance_direction(self):
        x = pd.DataFrame(dict(days=[1, 2, 3], event=[1, 1, 0]))
        self.assertEqual(concordance(x, np.array([3, 2, 1])), 1)


class TestCohorts(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.train = prepare(read("rotterdam"), "rotterdam")
        cls.test = prepare(read("gbsg"), "gbsg")
        cls.model, _ = fit(cls.train, FULL)

    def test_population(self):
        self.assertEqual((len(self.train), self.train.event.sum()), (1546, 1059))
        self.assertEqual((len(self.test), self.test.event.sum()), (686, 299))

    def test_no_outcome_leakage(self):
        risk = estimate(self.model, self.test)[1]
        changed = self.test.assign(days=1, event=0)
        np.testing.assert_allclose(risk, estimate(self.model, changed)[1])

    def test_absolute_risk(self):
        score, risk = estimate(self.model, self.test)
        self.assertTrue(((risk > 0) & (risk < 1)).all())
        self.assertTrue((np.diff(risk[np.argsort(score)]) >= 0).all())
        self.assertAlmostEqual(concordance(self.test, score), .668897, places=5)

"""lines: held to MCS's n2_line_sizing.py and vacuum_sizing.py, and to the Moody chart."""
import random
import unittest

from tests import _paths  # noqa: F401
from flow_pack import lines as L
import mcs_flow as ref


class SameAsMcs(unittest.TestCase):
    def test_colebrook(self):
        rnd = random.Random(4)
        for _ in range(500):
            re, eps, d = 10 ** rnd.uniform(2, 7), rnd.uniform(0.0, 0.5), rnd.uniform(2.0, 200.0)
            self.assertEqual(L.colebrook(re, eps, d), ref.colebrook(re, eps, d))

    def test_viscous_conductance(self):
        rnd = random.Random(5)
        for _ in range(300):
            a = (rnd.uniform(1, 30), rnd.uniform(10, 2000), rnd.uniform(0.1, 10), rnd.uniform(1e-5, 3e-5))
            self.assertEqual(L.c_viscous_long_tube(*a), ref.c_viscous_long_tube(*a))


class Physics(unittest.TestCase):
    def test_moody_points(self):
        self.assertEqual(L.colebrook(1000.0, 0.0, 1.0), 0.064)
        self.assertAlmostEqual(L.colebrook(1e5, 0.0, 1.0), 0.0180, places=4)        # smooth pipe
        self.assertAlmostEqual(L.colebrook(1e6, 0.001, 1.0), 0.0199, places=4)      # eps/d 1e-3

    def test_series(self):
        self.assertAlmostEqual(L.series(100.0, 100.0), 50.0)
        self.assertAlmostEqual(L.series(300.0, 600.0, 600.0), 150.0)


if __name__ == "__main__":
    unittest.main()

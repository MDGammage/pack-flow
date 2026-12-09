"""isentropic: held to MCS's nozzle_gas_dynamics.py on random cases, and to textbook values."""
import math
import random
import unittest

from tests import _paths  # noqa: F401
from flow_pack import isentropic as I
import mcs_flow as ref

GAMMAS = (1.4, 1.667, 1.3)


class SameAsMcs(unittest.TestCase):
    def test_choked_k(self):
        rnd = random.Random(1)
        for _ in range(500):
            g, Rs, T = rnd.uniform(1.1, 1.7), rnd.uniform(100, 3000), rnd.uniform(200, 600)
            self.assertEqual(I.choked_k(g, Rs, T), ref.choked_k(g, Rs, T))

    def test_area_ratio_and_its_inverse(self):
        rnd = random.Random(2)
        for _ in range(300):
            g, M = rnd.choice(GAMMAS), rnd.uniform(0.05, 8.0)
            self.assertEqual(I.area_ratio(M, g), ref.area_ratio(M, g))
            ar = rnd.uniform(1.0, 50.0)
            for sup in (True, False):
                self.assertEqual(I.mach_from_area_ratio(ar, g, sup), ref.mach_from_area_ratio(ar, g, sup))
            self.assertEqual(I.p0_over_p(M, g), ref.p0_over_p(M, g))
            self.assertEqual(I.t0_over_t(M, g), ref.t0_over_t(M, g))


class Physics(unittest.TestCase):
    def test_sonic_throat_and_a_textbook_point(self):
        self.assertAlmostEqual(I.area_ratio(1.0, 1.4), 1.0, places=12)
        self.assertAlmostEqual(I.area_ratio(2.0, 1.4), 1.6875, places=4)        # NACA 1135
        self.assertAlmostEqual(I.p0_over_p(1.0, 1.4), 1.8929, places=4)         # critical ratio, air
        self.assertAlmostEqual(I.mach_from_area_ratio(1.6875, 1.4), 2.0, places=6)
        self.assertAlmostEqual(I.mach_from_area_ratio(1.6875, 1.4, supersonic=False), 0.3722, places=3)

    def test_choked_mass_flow_of_air(self):
        # 1 mm2 throat, 1 bar, 293 K air: mdot = 0.6847 A P0 / sqrt(Rs T0) = 0.2361 g/s
        mdot = 1e-6 * 1e5 * I.choked_k(1.4, 287.05, 293.0)
        self.assertAlmostEqual(mdot * 1e3, 0.2361, places=4)
        self.assertAlmostEqual(I.area(2.0), math.pi, places=12)


if __name__ == "__main__":
    unittest.main()

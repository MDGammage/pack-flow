"""paschen: held to MCS's paschen_conductors.py, and to the curve's shape."""
import math
import random
import unittest

from tests import _paths  # noqa: F401
from flow_pack import paschen as P
import mcs_flow as ref


class SameAsMcs(unittest.TestCase):
    def test_townsend_minimum_and_reduced(self):
        rnd = random.Random(6)
        for _ in range(500):
            A, B, g = rnd.uniform(1, 20), rnd.uniform(50, 400), rnd.uniform(0.001, 0.2)
            pd = 10 ** rnd.uniform(-2, 2)
            self.assertEqual(P.townsend(pd, A, B, g), ref.townsend(pd, A, B, g))
            self.assertEqual(P.fit_minimum(A, B, g), ref.fit_minimum(A, B, g))
            vmin, pdmin = rnd.uniform(100, 400), rnd.uniform(0.2, 5)
            self.assertEqual(P.reduced(pd, vmin, pdmin), ref.reduced(pd, vmin, pdmin))


class Physics(unittest.TestCase):
    def test_the_minimum_is_the_minimum(self):
        A, B, g = 15.0, 365.0, 0.01                  # air-like, Torr cm
        vmin, pdmin = P.fit_minimum(A, B, g)
        self.assertAlmostEqual(P.townsend(pdmin, A, B, g), vmin, places=6)
        for f in (0.5, 0.9, 1.1, 3.0):
            self.assertGreater(P.townsend(pdmin * f, A, B, g), vmin)
        self.assertEqual(P.townsend(1e-4, A, B, g), math.inf)
        edge = math.log(1.0 + 1.0 / g) / A         # the left branch's asymptote
        self.assertEqual(P.townsend(edge * (1 - 1e-9), A, B, g), math.inf)
        just_right = P.townsend(edge * (1 + 1e-6), A, B, g)
        self.assertTrue(math.isfinite(just_right) and just_right > 1e6 * vmin / 100)

    def test_lowest_on_span(self):
        self.assertEqual(P.lowest_on_span(0.1, 10.0, 300.0, 1.0), (300.0, 1.0))
        v, pd = P.lowest_on_span(2.0, 10.0, 300.0, 1.0)
        self.assertEqual(pd, 2.0)
        self.assertEqual(v, P.reduced(2.0, 300.0, 1.0))
        self.assertEqual(P.lowest_on_span(0.01, 0.2, 300.0, 1.0)[1], 0.2)


if __name__ == "__main__":
    unittest.main()

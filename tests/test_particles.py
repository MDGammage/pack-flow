"""particles: held to MCS's capture and cyclone calcs, and to the slip regime's limits."""
import random
import unittest

from tests import _paths  # noqa: F401
from flow_pack import particles as P
import mcs_flow as ref


class SameAsMcs(unittest.TestCase):
    def test_slip_relaxation_and_mean_free_path(self):
        rnd = random.Random(3)
        for _ in range(500):
            kn = 10 ** rnd.uniform(-3, 4)
            self.assertEqual(P.cunningham(kn), ref.cunningham_of_kn(kn))
            d, rho, mu = 10 ** rnd.uniform(-8, -4), rnd.uniform(1000, 9000), rnd.uniform(1e-5, 3e-5)
            cc = P.cunningham(kn)
            self.assertEqual(P.relaxation_time(d, rho, cc, mu), ref.tau_p_cfv(d, rho, cc, mu))
            p_torr, T, M = 10 ** rnd.uniform(-1, 3), rnd.uniform(250, 400), rnd.uniform(0.002, 0.05)
            self.assertEqual(P.mean_free_path(mu, p_torr * 133.322, T, M), ref.lam_kt(mu, p_torr, T, M))


class Physics(unittest.TestCase):
    def test_limits(self):
        self.assertAlmostEqual(P.cunningham(1e-6), 1.0, places=5)                 # continuum
        self.assertAlmostEqual(P.cunningham(1e4) / 1e4, 1.257 + 0.4, places=3)  # free molecular: 1.657 Kn
        # N2 at 1 atm, 293 K: about 66 nm
        self.assertAlmostEqual(P.mean_free_path(1.76e-5, 101325, 293.15, 28.0134e-3) * 1e9, 66.0, delta=2.0)

    def test_diameter_for_inverts_the_relaxation_time(self):
        def tau(d):
            return P.relaxation_time(d, 4000, P.cunningham(P.knudsen(50e-6, d)), 1.96e-5)
        d = P.diameter_for(1e-3, tau)
        self.assertAlmostEqual(tau(d) / 1e-3, 1.0, places=6)


if __name__ == "__main__":
    unittest.main()

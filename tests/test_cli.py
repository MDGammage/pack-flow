"""bin/flow-calc prints what the library returns."""
import os
import subprocess
import sys
import unittest

from tests import _paths
from flow_pack import isentropic, paschen

CLI = os.path.join(_paths.ROOT, "bin", "flow-calc")


def run(*args):
    return subprocess.run([sys.executable, CLI, *args], capture_output=True, text=True)


class Cli(unittest.TestCase):
    def test_commands(self):
        self.assertEqual(run("mach", "1.6875", "1.4").stdout.strip(),
                         "%.6g" % isentropic.mach_from_area_ratio(1.6875, 1.4))
        self.assertEqual(run("paschen", "1", "15", "365", "0.01").stdout.strip(),
                         "%.6g" % paschen.townsend(1.0, 15.0, 365.0, 0.01))
        self.assertEqual(run("choked", "1.4", "287.05", "293", "1", "100000").stdout.strip(),
                         "%.6g" % (isentropic.area(1e-3) * 1e5 * isentropic.choked_k(1.4, 287.05, 293.0)))

    def test_bad_input(self):
        self.assertEqual(run("nope").returncode, 2)
        self.assertEqual(run("mach").returncode, 2)


if __name__ == "__main__":
    unittest.main()

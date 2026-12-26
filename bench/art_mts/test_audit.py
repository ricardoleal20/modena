"""Run with python3 -B -m unittest discover -s bench/art_mts from the repo root."""

import math
import tempfile
import unittest
from decimal import Decimal as D, localcontext
from pathlib import Path
from types import SimpleNamespace

from audit import Model, audit, binary64


# Two accepted F=4 Verlet steps from the original release-mode sweep.
TRACE = """frequency,method,tick,h_ticks,n,q1,q2,p1,p2,D,E
4,art_mts_example,1024,1024,1,4.98992919921875000e-1,2.42126464843750000e-1,-3.21638970630697685e-2,-2.47981795250608705e-1,1.41711262525945391e-3,1.60371283636698758e-3
4,art_mts_example,2048,1024,1,4.95979512867116057e-1,2.19002275593673801e-1,-6.40855627745954004e-2,-4.80329941002577476e-1,1.64797034894437113e-3,1.86005413392580782e-3
"""


class AuditTests(unittest.TestCase):
    def check(self, trace, **kwargs):
        with tempfile.TemporaryDirectory() as root, localcontext() as ctx:
            ctx.prec = 50
            path = Path(root) / "trace.csv"
            path.write_text(trace)
            options = dict(trace=path, config=None, method=[], lambda1=0., lambda2=0., energy=.25)
            options.update(kwargs)
            return audit(SimpleNamespace(**options))

    def test_binary_recovery_and_harmonic_solution(self):
        self.assertEqual(binary64("0.1"), D.from_float(0.1))
        self.assertNotEqual(binary64("0.1"), D("0.1"))
        with localcontext() as ctx:
            ctx.prec = 50
            m = Model((D(1), D(4)), (D(0), D(0)), D(0))
            x = (D("0.5"), D("0.25"), D(0), D(0))
            y = m.flow(x, 2048, True)
            self.assertAlmostEqual(float(y[1]), math.cos(.5) / 4, places=15)
            self.assertAlmostEqual(float(y[3]), -math.sin(.5), places=15)
            self.assertLess(abs(m.energies(y)[0] - m.energies(x)[0]), D("1e-40"))

    def test_two_steps_with_raw_baseline(self):
        results = self.check(TRACE + "4,raw,2048,2048,1,0,0,0,0,NaN,NaN\n")
        self.assertEqual(len(results), 1)
        self.assertEqual(results[0]["endpoints"], 2)
        self.assertAlmostEqual(float(results[0]["D_ratio"]), 0.9472971503417, places=12)
        self.assertAlmostEqual(float(results[0]["global_z_ratio"]), 0.7009628475487, places=12)

    def test_bad_local_bounds(self):
        with self.assertRaisesRegex(ValueError, "D_ratio"):
            self.check(TRACE.replace("1.41711262525945391e-3", "1e-4"))
        with self.assertRaisesRegex(ValueError, "H_ratio"):
            self.check(TRACE.replace("1.60371283636698758e-3", "1e-4"))
        with self.assertRaisesRegex(ValueError, "nonfinite"):
            self.check(TRACE.replace("1.41711262525945391e-3", "NaN"))

    def test_component_error_survives_cancellation_in_total_energy(self):
        # Synthetic y counterbalances the two kinetic energy changes.
        with localcontext() as ctx:
            ctx.prec = 50
            m = Model((D(1), D(4)), (D(0), D(0)), D("0.5"))
            x = (D("0.5"), D("0.25"), D(0), D(0))
            q1, q2, p1, p2 = m.flow(x, 1024, True)
            y = (q1, q2, -(p1*p1 + D("0.00002")).sqrt(), -(p2*p2 - D("0.00002")).sqrt())
            self.assertLess(abs(m.energies(y)[0] - m.energies(x)[0]), D("1e-40"))
            row = "4,art_mts_example,1024,1024,1," + ",".join(map(str, y)) + ",0.001,1e-7"
            with self.assertRaisesRegex(ValueError, "E1_ratio"):
                self.check(TRACE.splitlines()[0] + "\n" + row)

    def test_bad_clock_and_missing_input(self):
        with self.assertRaisesRegex(ValueError, "tick sequence"):
            self.check(TRACE.replace(",2048,", ",2047,"))
        with self.assertRaisesRegex(ValueError, "incomplete trace"):
            self.check(TRACE.rsplit("\n", 2)[0])
        with self.assertRaisesRegex(ValueError, "no auditable"):
            self.check(TRACE, method=["missing"])


if __name__ == "__main__":
    unittest.main()

"""Regression checks on the archived budgets, independent audit and paired timings."""
import csv
from decimal import localcontext
from fractions import Fraction
from io import StringIO
import json
import unittest

import audit
import audit_reuse as ar
from compare_reuse import bootstrap
from test_audit import TRACE


class ReuseTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fixture = json.loads(ar.REFERENCE.read_text())["cases"][0]
        cls.steps = list(csv.DictReader(StringIO(TRACE)))

    def test_budget_rounding_is_conservative(self):
        self.assertLess(Fraction(ar.budget("1/50000")), Fraction(1, 50000))
        self.assertEqual(Fraction(ar.budget("1/256")), Fraction(1, 256))

    def test_incomplete_prefix_requires_explicit_opt_in_and_keeps_original_budget(self):
        with localcontext() as ctx:
            ctx.prec = 50
            args = ar.settings(self.fixture)
            model, x, horizon, z, energy = args
            with self.assertRaisesRegex(ValueError, "incomplete"):
                audit.ratios(model, x, self.steps[:1], horizon, z, energy)
            first = audit.ratios(model, x, self.steps[:1], horizon, z, energy,
                                 require_complete=False)
            d = audit.binary64(self.steps[0]["D"])
            amplification = model.propagation(x, audit.TICK * horizon, energy)
            expected = d * amplification * horizon / (z * int(self.steps[0]["h_ticks"]))
            self.assertEqual(first["D_budget_spectral"], expected)
            bad = [dict(self.steps[0], D="1e-18")]
            with self.assertRaisesRegex(ValueError, "exceeds|inconclusive"):
                audit.ratios(model, x, bad, horizon, z, energy, require_complete=False)

    def test_terminal_test_uses_box_not_witness_only(self):
        with localcontext() as ctx:
            ctx.prec = 50
            model, x, _, z, _ = ar.settings(self.fixture)
            ar.terminal(self.fixture, model, z, ar.state(self.steps[-1]))
            with self.assertRaisesRegex(ValueError, "terminal box"):
                ar.terminal(self.fixture, model, z, x)

    def test_paired_resampling_keeps_block_common_mode(self):
        pair = ("reuse", "mts_tuned")
        base = [1.] * 6 + [99.] * 6
        samples = {"reuse": base, "mts_tuned": [2 * t for t in base]}
        self.assertEqual(bootstrap(samples, [pair], 6, 0), {})
        self.assertEqual(bootstrap(samples, [pair], 12, 0)[pair], (0.5, 0.5))

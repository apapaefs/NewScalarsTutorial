"""Coupling projection, including normalization to the student's final validation row."""
import csv
import json
import math
from pathlib import Path
import re
import shlex
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from CrossSectionFit.differential_fit import DifferentialFit
from CrossSectionFit.plot_significance import load_validation, project_yields

ROOT = Path(__file__).resolve().parents[1]
POINT = dict(m_eta0_GeV=400., stheta=.2, ctheta=math.sqrt(.96), eta0_width_GeV=1.864508,
             lambda_112_GeV=100., lambda_122_GeV=100.)


class SignificancePlaneTests(unittest.TestCase):
    def test_student_command_and_grid(self):
        # Different yields from the classroom example detect hard-coded inputs.
        winner = {"cuts": {"m_bb": [80, 150]}, "provenance": {"split_seed": 1234}}
        final = {"S": 2.5, "B": 9., "background": {"effective_mc_events": 16}}
        report = dict(winner, partition="validation", signal_point=POINT, luminosity_fb=1800.,
                      min_background_effective_mc_events=10, cutflow=[{"S": 40., "B": 70.}, final])
        guide = (ROOT / "docs/significance_plane.md").read_text()
        command = re.search(r"<!-- student-command: significance_plane -->\n```bash\n(.*?)\n```", guide, re.S)
        args = shlex.split(command.group(1))
        args[:2] = [sys.executable, str(ROOT / args[1])]
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            summary, cuts = (base / name for name in args[2:])
            for path, data in [(summary, report), (cuts, winner)]:
                path.parent.mkdir(parents=True)
                path.write_text(json.dumps(data))
            result = subprocess.run(args, cwd=base, capture_output=True, text=True)
            self.assertEqual(result.returncode, 0, result.stderr)
            output = summary.parent / "coupling_plane/significance_plane"
            self.assertTrue(output.with_suffix(".png").read_bytes().startswith(b"\x89PNG"))
            self.assertTrue(output.with_suffix(".pdf").read_bytes().startswith(b"%PDF"))
            with output.with_suffix(".csv").open() as handle:
                rows = {(float(r["lambda112_GeV"]), float(r["lambda122_GeV"])): r for r in csv.DictReader(handle)}
            self.assertEqual({float(r["B"]) for r in rows.values()}, {9.})
            ref = rows[100, 100]
            self.assertEqual(float(ref["S"]), 2.5)
            self.assertAlmostEqual(float(ref["S_over_sqrt_B"]), 2.5/3)
            self.assertAlmostEqual(float(ref["sigma_prod_fb"]), .29828194)
            # Halve lambda112. Its hh partial width is one quarter of the reference value.
            half = rows[50, 100]
            expected_width = 1.864508 - .75 * .776501798
            self.assertAlmostEqual(float(half["eta_width_GeV"]), expected_width)
            self.assertAlmostEqual(float(half["sigma_prod_fb"]), .30398282)
            self.assertAlmostEqual(float(half["S_over_sqrt_B"]), (2.5/3) * (.30398282/.29828194)
                                   * (1.864508/expected_width))
            self.assertEqual(float(rows[100, 300]["BR_ZZ_over_ref"]), 1.)
            self.assertGreater(float(rows[100, 300]["S"]), 2.5)

            for change in [dict(partition="training"), dict(cuts={"pt_bb": [0, None]}),
                           dict(provenance={"split_seed": 12})]:
                summary.write_text(json.dumps(dict(report, **change)))
                with self.subTest(change=change), self.assertRaisesRegex(ValueError, "validation"):
                    load_validation(summary, cuts)

    def test_other_slice_closed_hh_channel_and_undefined_normalizations(self):
        fit = DifferentialFit.load()
        point = dict(POINT, m_eta0_GeV=240., stheta=.1, ctheta=math.sqrt(.99), eta0_width_GeV=.6,
                     lambda_112_GeV=40., lambda_122_GeV=200.)
        widths, rates, _, scores = project_yields(fit, point, 1., 4., [40, 50], [80, 200])
        np.testing.assert_array_equal(widths, [.6, .6])
        self.assertEqual(scores[1, 0], .5)
        self.assertAlmostEqual(rates[0, 1], 1000*fit.total.sigma_pb(240., .6, .1, 50, 80))
        with self.assertRaisesRegex(ValueError, "positive selected background"):
            project_yields(fit, point, 1., 0., [40], [200])
        with self.assertRaisesRegex(ValueError, "reference production"):
            project_yields(fit, dict(point, stheta=0., ctheta=1., lambda_112_GeV=0.), 1., 4., [40], [200])
        *_, empty = project_yields(fit, point, 0., 4., [40], [200])
        self.assertEqual(empty[0, 0], 0.)

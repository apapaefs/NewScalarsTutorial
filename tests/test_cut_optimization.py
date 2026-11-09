"""Check joint selections, luminosity weights, held-out evaluation and real ROOT I/O."""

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
import uproot

from jetanalyzer import bb4l_analysis as analysis
from jetanalyzer import optimize_bb4l as optimize

ROOT = Path(__file__).resolve().parents[1]
PAIR = np.array([[62.5, 60., 0., 0.], [62.5, -60., 0., 0.]])
LEPTON_VECTORS = np.array([[100., 45., 0., 89.3], [100., -45., 0., 89.3],
                           [100., 0., 45., -89.3], [100., 0., -45., -89.3]])


def write_input(base, name='signal', n=16, changes=None):
    """Synthetic kinematics/rates, with a small synthetic SLHA provenance card."""
    path = base / (name + '.root')
    weight = 1. if name == 'signal' else 2.
    payload = {'evweight': np.full(n, weight),
               'theJets': np.full((n, 5, 100), -999.), 'numJets': np.zeros(n, dtype=np.int32),
               'thebJets': np.full((n, 5, 100), -999.), 'numbJets': np.full(n, 2, dtype=np.int32),
               'bHadronMultiplicity': np.full((n, 100), -1, dtype=np.int32)}
    payload['thebJets'][:, :4, :2] = PAIR.T
    payload['bHadronMultiplicity'][:, :2] = 1
    for group, vector in zip(analysis.LEPTONS, LEPTON_VECTORS):
        payload['num' + group] = np.ones(n, dtype=np.int32)
        payload['the' + group] = np.full((n, 4, 100), -999.)
        payload['the' + group][:, :, 0] = vector
    if changes:
        changes(payload)
    with uproot.recreate(path) as f:
        f.mktree('Data', {key: np.dtype((v.dtype, v.shape[1:])) if v.ndim > 1 else v.dtype
                          for key, v in payload.items()})
        f['Data'].extend(payload)
    lhe = base / 'synthetic.lhe'
    lhe.write_text('<LesHouchesEvents>\n<header>\n<slha>\nBLOCK MASS\n25 125\n99925 400\n'
                   'BLOCK BSM\n13 0.9797958971132712\n14 0.2\n16 100\n17 100\n'
                   'DECAY 25 0.005\nDECAY 99925 1.8\n</slha>\n</header>\n</LesHouchesEvents>\n')
    info = {'root_file': path.name, 'requested_events': n, 'jet_algorithm': 'anti-kt',
            'jet_radius': .4, 'b_tag': 'GhostBHadrons', 'mpi': True, 'common_card_sha256': 'synthetic',
            'lhe_file': str(lhe), 'lhe_sha256': analysis.checksum(lhe)}
    path.with_suffix('.json').write_text(json.dumps(info))
    path.with_suffix('.out').write_text("Statistics for Les Houches event handler 'TutorialLHE':\n"
                                      f'Cross-section\n(nb)\nTotal: {n} {n} 2.00000e-03\n')
    return path


def toy(weights, mbb=None):
    n = len(weights)
    data = {name: np.ones(n) for name in analysis.VARIABLES}
    data['m_bb'] = np.asarray(mbb if mbb is not None else [125.]*n)
    stages = {name: np.ones(n, dtype=bool) for name in ('input', 'four_leptons', 'two_bjets')}
    return analysis.EventSample(Path('synthetic.root'), {}, {'cross_section_pb': .008},
                                np.asarray(weights, dtype=float), data, stages)


class CutOptimizationTests(unittest.TestCase):
    def test_charge_groups_acceptance_pair_reconstruction_and_padding(self):
        def changes(p):
            p['numantiMuons'][1] = 0
            p['numElectrons'][2] = 2
            p['theElectrons'][2, :, 1] = LEPTON_VECTORS[0]
            p['theElectrons'][3, :, 0] = [10., 9., 0., 0.]
            p['theElectrons'][4, :, 0] = [100., 10., 0., 10.*math.sinh(2.6)]
            p['numbJets'][5] = 1
            p['numbJets'][6] = 3
            p['thebJets'][6, :4, 2] = PAIR[0]
            p['bHadronMultiplicity'][6, 2] = 1
            p['thebJets'][7, 1, 0] = 24.9
            p['numElectrons'][8] = 2
            p['theElectrons'][8, :, 1] = [5., 5., 0., 0.]
            p['thebJets'][9, 1, 0] = 25.
        with tempfile.TemporaryDirectory() as directory:
            sample = analysis.read_sample(write_input(Path(directory), n=10, changes=changes))
            self.assertEqual(np.flatnonzero(sample.stages['two_bjets']).tolist(), [0, 8, 9])
            self.assertEqual(sample.values['m_bb'][0], 125.)
            self.assertEqual(sample.values['m_4l'][0], 400.)
            self.assertEqual(sample.values['pt_bb'][0], 0.)
            self.assertEqual(sample.values['ht'][0], 120.)
            self.assertAlmostEqual(sample.values['dr_bb'][0], math.pi)

    def test_bad_records_metadata_and_signal_card(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            for branch, value, message in [('numElectrons', 100, 'truncation'),
                                            ('evweight', -1., 'positive weights')]:
                with self.subTest(branch=branch):
                    path = write_input(base, changes=lambda p: p[branch].__setitem__(0, value))
                    with self.assertRaisesRegex(ValueError, message):
                        analysis.read_sample(path)
            path = write_input(base)
            sample = analysis.read_sample(path)
            point = analysis.signal_point(sample.run)
            self.assertEqual(point['m_eta0_GeV'], 400.)
            self.assertAlmostEqual(point['theta_rad'], math.asin(.2))
            self.assertEqual(point['lambda_112_GeV'], 100.)
            with self.assertRaisesRegex(ValueError, 'checksum'):
                analysis.signal_point(dict(sample.run, lhe_sha256='wrong'))
            info = dict(sample.run, requested_events=17)
            path.with_suffix('.json').write_text(json.dumps(info))
            with self.assertRaisesRegex(ValueError, 'Incomplete/mismatched'):
                analysis.read_sample(path)

    def test_joint_correlated_cuts_and_inclusive_endpoints(self):
        sample = toy([1., 1., 1., 1.], [100., 150., 100., 150.])
        sample.values['m_4l'] = np.array([400., 500., 400., 500.])
        cuts = {'m_bb': [100, 125], 'm_4l': [390, 410]}
        joint = analysis.selection_masks(sample, cuts)
        self.assertEqual(joint['m_4l'].tolist(), [True, False, True, False])
        self.assertEqual(np.count_nonzero(joint['m_4l']), 2)  # Marginal efficiencies would incorrectly give one.
        reverse = analysis.selection_masks(sample, dict(reversed(list(cuts.items()))))
        np.testing.assert_array_equal(list(joint.values())[-1], list(reverse.values())[-1])
        for invalid in ({'typo': [0, 1]}, {'ht': [2, 1]}, {'m_bb': [0, math.nan]}, {'ht': [0]}):
            with self.assertRaises(ValueError):
                analysis.validate_cuts(invalid)

    def test_pb_fb_conversion_weights_subsets_and_mc_error(self):
        sample = toy([1., 2., 3., 4.])
        sample.statistics['cross_section_pb'] = 2.
        split = analysis.partition_masks(4, 7)
        self.assertFalse(np.any(split['training'] & split['validation']))
        self.assertTrue(np.all(split['training'] | split['validation']))
        np.testing.assert_array_equal(split['training'], analysis.partition_masks(4, 7)['training'])
        for subset in split.values():
            row = analysis.yield_row(sample, np.ones(4, dtype=bool), subset, 3.)
            self.assertAlmostEqual(row['expected_events'], 6000.)
        selected = np.array([True, False, True, False])
        row = analysis.yield_row(sample, selected, np.ones(4, dtype=bool), 3.)
        self.assertEqual(row['expected_events'], 2400.)
        self.assertAlmostEqual(row['mc_error'], 600.*math.sqrt(10.))
        self.assertAlmostEqual(row['effective_mc_events'], 16./10.)
        self.assertEqual(row['efficiency'], .4)

    def test_scan_ranks_joint_score_and_refuses_empty_or_sparse_background(self):
        signal = toy([1.]*8, [110.]*5 + [140.] + [160.]*2)
        background = toy([1.]*8, [110.] + [140.]*3 + [160.]*4)
        samples = {'signal': signal, 'background': background}
        subsets = {name: np.ones(8, dtype=bool) for name in samples}
        trials, best = optimize.scan_cuts(samples, subsets,
                                          {'m_bb': [[90, 120], [90, 150], [90, 200], [1000, None]]}, {}, 1., 2.)
        self.assertEqual(best['trial'], 2)
        self.assertEqual((best['S'], best['B'], best['S_over_sqrt_B']), (6., 4., 3.))
        self.assertFalse(trials[0]['rankable'])  # Its higher score uses only one background MC event.
        self.assertIsNone(trials[-1]['S_over_sqrt_B'])
        self.assertFalse(trials[-1]['rankable'])
        _, best = optimize.scan_cuts(samples, subsets, {'m_bb': [[1000, None]]}, {}, 1., 2.)
        self.assertIsNone(best)
        with self.assertRaises(ValueError):
            optimize.scan_cuts(samples, subsets, {'m_bb': [[1, 2]]}, {'m_bb': [1, 2]}, 1., 2.)

    def test_training_scan_does_not_use_validation_kinematics(self):
        samples = {'signal': toy([1.]*16, [110., 140., 160., 180.]*4),
                   'background': toy([1.]*16, [110., 140., 160., 180.]*4)}
        subsets = {name: analysis.partition_masks(16, 41+i)['training'] for i, name in enumerate(samples)}
        grid = {'m_bb': [[100, 150], [100, 200]]}
        before, _ = optimize.scan_cuts(samples, subsets, grid, {}, 1., 1.)
        for label, sample in samples.items():
            sample.values['m_bb'][~subsets[label]] = 9999.
        after, _ = optimize.scan_cuts(samples, subsets, grid, {}, 1., 1.)
        self.assertEqual(before, after)

    def test_plot_integrals_include_flow_bins_and_empty_samples(self):
        # Put selected events outside BOTH ends of the mass plot, with unequal weights.
        samples = {'signal': toy([1., 2., 3., 4.]), 'background': toy([1.]*4)}
        samples['signal'].values['m_4l'] = np.array([100., 400., 600., 1200.])
        subsets = {name: np.ones(4, dtype=bool) for name in samples}
        selected = dict(subsets, background=np.zeros(4, dtype=bool))
        with tempfile.TemporaryDirectory() as directory:
            flows = optimize.save_plots(samples, subsets, selected, 1., Path(directory), 'training')
        for mode, expected in [('shape', 1.), ('yield', 8.)]:
            flow = flows[mode + '_m_4l']['signal']
            self.assertAlmostEqual(flow['underflow_integral'], expected * .1)
            self.assertAlmostEqual(flow['overflow_integral'], expected * .4)
            self.assertAlmostEqual(flow['in_range_integral'], expected * .5)
            empty = flows[mode + '_m_4l']['background']
            self.assertEqual(sum(empty[k] for k in ('underflow_integral', 'in_range_integral', 'overflow_integral')), 0.)

    def test_exact_guide_commands_outputs_and_frozen_validation(self):
        guide = (ROOT / 'docs/cut_optimization.md').read_text()
        commands = re.findall(r'<!-- student-command: (optimization_\w+) -->\n```bash\n(.*?)\n```', guide, re.S)
        self.assertEqual(len(commands), 4)
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            signal, background = write_input(base), write_input(base, 'background')
            for _, command in commands:
                args = shlex.split(command)
                args[:4] = [sys.executable, str(ROOT / args[1]), str(signal), str(background)]
                for option in ('--cuts', '--scan'):
                    if option in args:
                        i = args.index(option)+1
                        path = Path(args[i])
                        args[i] = str(base / Path(*path.parts[1:]) if path.parts[0] == 'results' else ROOT / path)
                args += ['--output-dir', directory, '--min-background-mc', '2']
                result = subprocess.run(args, capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
            for tag in ('cut_baseline', 'cut_selected', 'cut_validation'):
                self.assertEqual(len(list((base / tag).glob('*.png'))), 10)
                self.assertEqual(len(list((base / tag).glob('*.pdf'))), 10)
            # Empty selections are finite, readable outputs, with undefined S/sqrt(B).
            selected = json.loads((base / 'cut_selected/summary.json').read_text())
            self.assertEqual(selected['cutflow'][-1]['S'], 0.)
            self.assertIsNone(selected['cutflow'][-1]['S_over_sqrt_B'])
            baseline = json.loads((base / 'cut_baseline/summary.json').read_text())
            for key, flows in baseline['histograms'].items():
                for label, flow in flows.items():
                    integral = sum(flow[k] for k in ('in_range_integral', 'underflow_integral', 'overflow_integral'))
                    expected = 1. if key.startswith('shape_') else baseline['cutflow'][-1][label]['expected_events']
                    self.assertAlmostEqual(integral, expected)
            sets = []
            for tag in ('cut_baseline', 'cut_validation'):
                with (base / tag / 'events.csv').open() as handle:
                    sets.append({(r['sample'], r['event_index']) for r in csv.DictReader(handle)})
            self.assertFalse(sets[0] & sets[1])
            self.assertEqual(len(sets[0] | sets[1]), 32)
            repeated = subprocess.run(args, capture_output=True, text=True)
            self.assertNotEqual(repeated.returncode, 0)
            self.assertIn('Results already exist', repeated.stderr)
            wrong_seed = subprocess.run(args + ['--overwrite', '--split-seed', '2'], capture_output=True, text=True)
            self.assertNotEqual(wrong_seed.returncode, 0)
            self.assertIn('Frozen cuts', wrong_seed.stderr)
            forbidden = subprocess.run(args + ['--overwrite', '--scan', str(ROOT / 'cards/analysis/bb4l_scan.json')],
                                       capture_output=True, text=True)
            self.assertNotEqual(forbidden.returncode, 0)
            self.assertIn('Scan only the training', forbidden.stderr)
            # Reusing a scan directory must not leave a stale winner after an unsupported scan.
            empty_grid = base / 'empty_grid.json'
            empty_grid.write_text('{"m_bb": [[1000, null]]}')
            failed_scan = subprocess.run([sys.executable, str(ROOT / 'jetanalyzer/optimize_bb4l.py'),
                                          str(signal), str(background), 'cut_scan', '--scan', str(empty_grid),
                                          '--output-dir', directory, '--overwrite'], capture_output=True, text=True)
            self.assertEqual(failed_scan.returncode, 0, failed_scan.stderr)
            self.assertIn('No supported optimum', failed_scan.stdout)
            self.assertFalse((base / 'cut_scan/best_cuts.json').exists())


if __name__ == '__main__':
    unittest.main()

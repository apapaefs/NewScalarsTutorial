#!/usr/bin/env python3
"""Plot, select and optimize bb+4l events; follow docs/cut_optimization.md."""

import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import re
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from jetanalyzer.bb4l_analysis import (
    OBJECTS, VARIABLES, checksum, compatible_samples, partition_masks, read_sample,
    score, selection_masks, signal_point, validate_cuts, yield_row,
)
from lheanalyzer.lhe_tools import histogram

# Students can apply cuts to any variable in bb4l_analysis.VARIABLES.
# These five overlays are enough to choose the first cut ranges.
PLOTS = {
    'm_bb': (r'$m_{bb}$ [GeV]', np.linspace(0, 300, 31)),
    'm_4l': (r'$m_{4\ell}$ [GeV]', np.linspace(150, 1150, 51)),
    'pt_bb': (r'$p_T(bb)$ [GeV]', np.linspace(0, 600, 31)),
    'ht': (r'$H_T$ [GeV]', np.linspace(0, 1000, 26)),
    'n_jets': ('Number of jets (including b-jets)', np.arange(-.5, 16)),
}


def write_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + '\n')


def write_csv(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def evaluate(samples, subsets, cuts, luminosity, minimum_mc):
    flows = {name: selection_masks(sample, cuts) for name, sample in samples.items()}
    rows = []
    for stage in flows['signal']:
        yields = {name: yield_row(sample, flows[name][stage], subsets[name], luminosity)
                  for name, sample in samples.items()}
        rows.append({'stage': stage, 'signal': yields['signal'], 'background': yields['background'],
                     **score(yields['signal'], yields['background'], minimum_mc)})
    return rows, {name: list(flow.values())[-1] for name, flow in flows.items()}


def scan_cuts(samples, subsets, grid, fixed, luminosity, minimum_mc):
    if not isinstance(grid, dict) or not grid:
        raise ValueError('The scan JSON must contain at least one observable and a list of windows.')
    if set(grid) & set(fixed):
        raise ValueError('Put a cut in either the scan or the fixed cuts, not both.')
    for name, windows in grid.items():
        if not isinstance(windows, list) or not windows:
            raise ValueError(f'{name}: supply a non-empty list of windows to try.')
        for window in windows:
            validate_cuts({name: window})
    count = math.prod(len(windows) for windows in grid.values())
    if count > 10000:
        raise ValueError('Use at most 10,000 cut combinations for this small teaching scan.')
    trials = []
    # Joint scan: each trial applies ALL its cuts to each event.
    for index, windows in enumerate(itertools.product(*grid.values()), 1):
        cuts = dict(fixed, **dict(zip(grid, windows)))
        rows, _ = evaluate(samples, subsets, cuts, luminosity, minimum_mc)
        trials.append({'trial': index, 'cuts': cuts, **rows[-1]})
    candidates = [trial for trial in trials if trial['rankable']]
    best = max(candidates, key=lambda trial: trial['S_over_sqrt_B']) if candidates else None
    return trials, best


def flat_row(row):
    result = {'stage': row['stage'], 'S': row['S'], 'B': row['B'],
              'S_over_sqrt_B': row['S_over_sqrt_B'], 'rankable': row['rankable'],
              'unranked_reasons': ';'.join(row['unranked_reasons']),
              'small_expected_B': row['small_expected_B'], 'small_expected_S': row['small_expected_S']}
    for sample in ('signal', 'background'):
        result.update({sample + '_' + key: value for key, value in row[sample].items()})
    return result


def save_plots(samples, subsets, selected, luminosity, destination, partition):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    flows, csv_rows = {}, []
    for normalization in ('shape', 'yield'):
        for name, (xlabel, edges) in PLOTS.items():
            fig, ax = plt.subplots(figsize=(7, 5), layout='constrained')
            key = normalization + '_' + name
            flows[key] = {}
            has_positive = False
            for label, color in (('signal', '#1f77b4'), ('background', '#ff7f0e')):
                sample = samples[label]
                mask = selected[label] & subsets[label]
                weights = sample.weights[mask]
                if normalization == 'shape':
                    factor = 1. / math.fsum(weights) if len(weights) else 1.
                else:
                    factor = 1000. * luminosity * sample.statistics['cross_section_pb'] / math.fsum(sample.weights[subsets[label]])
                total, sumw2, density, errors, flow = histogram(sample.values[name][mask], weights * factor, edges)
                flows[key][label] = flow
                has_positive |= bool(np.any(density > 0))
                caption = label.capitalize() + ('' if len(weights) else ' (no selected events)')
                ax.stairs(density, edges, color=color, label=caption)
                ax.errorbar((edges[:-1]+edges[1:])/2, density, yerr=errors, fmt='none', ecolor=color, alpha=.5)
                for i in range(len(total)):
                    csv_rows.append({'normalization': normalization, 'observable': name, 'sample': label,
                                     'left': edges[i], 'right': edges[i+1], 'bin_integral': total[i],
                                     'bin_sumw2': sumw2[i], 'density': density[i], 'density_mc_error': errors[i]})
            if normalization == 'yield' and has_positive:
                ax.set_yscale('log')
            ax.set_xlabel(xlabel)
            units = ' / bin' if name == 'n_jets' else ' / GeV'
            ax.set_ylabel(('Unit-area shape' if normalization == 'shape' else 'Expected events') + units)
            title = r'$b\bar b+4\ell$ (Herwig + HwSim), ' + partition
            ax.set_title(title + (f'\n{luminosity:g} fb$^{{-1}}$' if normalization == 'yield' else ''))
            ax.set_xlim(edges[0], edges[-1])
            ax.legend()
            for suffix in ('pdf', 'png'):
                fig.savefig(destination / f'{key}.{suffix}', dpi=160)
            plt.close(fig)
    write_csv(destination / 'histograms.csv', csv_rows)
    return flows


def save_events(samples, subsets, selected, luminosity, destination):
    fields = ['sample', 'event_index', 'weight', 'expected_weight', 'four_leptons', 'two_bjets', 'selected', *VARIABLES]
    with (destination / 'events.csv').open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for label, sample in samples.items():
            factor = 1000. * luminosity * sample.statistics['cross_section_pb'] / math.fsum(sample.weights[subsets[label]])
            for i in np.flatnonzero(subsets[label]):
                row = {name: sample.values[name][i] if math.isfinite(sample.values[name][i]) else '' for name in VARIABLES}
                row.update(sample=label, event_index=int(i), weight=sample.weights[i],
                           expected_weight=sample.weights[i]*factor, four_leptons=bool(sample.stages['four_leptons'][i]),
                           two_bjets=bool(sample.stages['two_bjets'][i]), selected=bool(selected[label][i]))
                writer.writerow(row)


def plot_scan(trials, destination):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 4), layout='constrained')
    for eligible, label, color in ((True, 'Enough background MC', '#1f77b4'),
                                   (False, 'Too little MC / no signal', '#999999')):
        points = [r for r in trials if r['rankable'] == eligible and r['S_over_sqrt_B'] is not None]
        if points:
            ax.scatter([r['trial'] for r in points], [r['S_over_sqrt_B'] for r in points],
                       color=color, marker='o' if eligible else 'x', label=label)
    ax.set_xlabel('Cut combination (trial number in scan.csv)')
    ax.set_ylabel(r'Training score $S/\sqrt{B}$')
    ax.set_title('Joint cut scan; zero-background estimates are undefined')
    if ax.get_legend_handles_labels()[0]:
        ax.legend()
    for suffix in ('pdf', 'png'):
        fig.savefig(destination / f'scan.{suffix}', dpi=160)
    plt.close(fig)


def run(args):
    if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', args.tag):
        raise ValueError('Use a simple output tag without spaces or slashes.')
    if not math.isfinite(args.luminosity_fb) or args.luminosity_fb <= 0:
        raise ValueError('Use a positive finite luminosity in fb^-1.')
    if not math.isfinite(args.min_background_mc) or args.min_background_mc < 1:
        raise ValueError('Require at least one effective background MC event; the lesson uses 10.')
    if args.scan and args.partition != 'training':
        raise ValueError('Scan only the training subset. Apply frozen cuts once to validation.')
    destination = args.output_dir / args.tag
    if destination.exists() and any(destination.iterdir()) and not args.overwrite:
        raise ValueError('Results already exist; use a new tag or --overwrite.')
    samples = {'signal': read_sample(args.signal), 'background': read_sample(args.background)}
    compatible_samples(*samples.values())
    point = signal_point(samples['signal'].run)
    hashes = {label: checksum(sample.path) for label, sample in samples.items()}
    if hashes['signal'] == hashes['background']:
        raise ValueError('The signal and background ROOT files have identical contents.')
    splits = {label: partition_masks(len(sample.weights), args.split_seed + i)
              for i, (label, sample) in enumerate(samples.items())}
    subsets = {label: split[args.partition] for label, split in splits.items()}
    provenance = {'split_seed': args.split_seed, 'source_sha256': hashes, 'objects': OBJECTS}
    cut_document = json.loads(args.cuts.read_text()) if args.cuts else {}
    if not isinstance(cut_document, dict):
        raise ValueError('The cut file must be a JSON object.')
    cuts = validate_cuts(cut_document.get('cuts', cut_document))
    if 'provenance' in cut_document and cut_document['provenance'] != provenance:
        raise ValueError('Frozen cuts require the original ROOT inputs, object definitions and split seed.')
    report = {'luminosity_fb': args.luminosity_fb, 'partition': args.partition,
              'min_background_effective_mc_events': args.min_background_mc,
              'signal_point': point, 'objects': OBJECTS, 'provenance': provenance,
              'samples': {label: {'root_file': str(sample.path), 'run': sample.run, 'herwig': sample.statistics,
                                  'inclusive_subset_events': int(np.count_nonzero(subsets[label]))}
                          for label, sample in samples.items()},
              'normalization': '1000 * luminosity_fb * final_Herwig_cross_section_pb / inclusive_subset_sumw',
              'score_note': 'S/sqrt(B) is a teaching optimization score. Small expected yields, incomplete backgrounds '
                            'and omitted systematic uncertainties prevent a discovery interpretation.',
              'mc_error_note': 'sqrt(sum(w^2)) times a fixed normalization; not the sqrt(B) counting fluctuation.'}
    # Validate input/configuration before creating output directories.
    if args.scan:
        grid = json.loads(args.scan.read_text())
        trials, best = scan_cuts(samples, subsets, grid, cuts, args.luminosity_fb, args.min_background_mc)
        destination.mkdir(parents=True, exist_ok=True)
        report.update(scan=grid, fixed_cuts=cuts, trials=trials, best=best)
        write_csv(destination / 'scan.csv', [dict(trial=r['trial'], cuts=json.dumps(r['cuts']), **flat_row(r)) for r in trials])
        # An unsuccessful --overwrite must not leave a previous winner behind.
        best_path = destination / 'best_cuts.json'
        if best_path.exists():
            best_path.unlink()
        if best is not None:
            write_json(best_path, {'cuts': best['cuts'], 'provenance': provenance})
        plot_scan(trials, destination)
        print(f'Scanned {len(trials)} combinations on training events.')
        if best is None:
            print('No supported optimum: use broader cuts or more background MC; no best_cuts.json was written.')
        else:
            print(f"Best supported trial {best['trial']}: S={best['S']:.6g}, B={best['B']:.6g}, S/sqrt(B)={best['S_over_sqrt_B']:.6g}")
            print('Freeze best_cuts.json and apply it once with --partition validation.')
    else:
        rows, selected = evaluate(samples, subsets, cuts, args.luminosity_fb, args.min_background_mc)
        destination.mkdir(parents=True, exist_ok=True)
        report.update(cuts=cuts, cutflow=rows)
        write_csv(destination / 'cutflow.csv', [flat_row(row) for row in rows])
        report['histograms'] = save_plots(samples, subsets, selected, args.luminosity_fb, destination, args.partition)
        save_events(samples, subsets, selected, args.luminosity_fb, destination)
        point_row = {key: point[key] for key in ('m_eta0_GeV', 'theta_rad', 'lambda_112_GeV', 'lambda_122_GeV')}
        point_row.update(partition=args.partition, luminosity_fb=args.luminosity_fb, cuts=json.dumps(cuts),
                         signal_root_sha256=hashes['signal'], background_root_sha256=hashes['background'])
        write_csv(destination / 'point_result.csv', [dict(point_row, **flat_row(rows[-1]))])
        print(f'{args.partition.capitalize()} subset; each sample normalized to {args.luminosity_fb:g} fb^-1:')
        print('Stage                MC signal / background          S          B   S/sqrt(B)')
        for row in rows:
            z = 'undefined' if row['S_over_sqrt_B'] is None else f"{row['S_over_sqrt_B']:.5g}"
            print(f"{row['stage']:<20} {row['signal']['mc_events']:>8} / {row['background']['mc_events']:<8} "
                  f"{row['S']:>10.5g} {row['B']:>10.5g} {z:>11}")
    write_json(destination / 'summary.json', report)
    print('S/sqrt(B) is an optimization score here; inspect MC counts and small-yield flags before interpreting it.')
    print(f'Saved results in {destination.resolve()}')
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('signal', type=Path, help='HwSim signal .root, with .json and .out beside it')
    parser.add_argument('background', type=Path, help='HwSim background .root, with .json and .out beside it')
    parser.add_argument('tag')
    parser.add_argument('--cuts', type=Path, help='JSON: observable -> [minimum, maximum]; null means no bound')
    parser.add_argument('--scan', type=Path, help='JSON: observable -> list of windows to try jointly')
    parser.add_argument('--partition', choices=['training', 'validation'], default='training')
    parser.add_argument('--luminosity-fb', type=float, default=3000.)
    parser.add_argument('--split-seed', type=int, default=31415)
    parser.add_argument('--min-background-mc', type=float, default=10., help='minimum effective selected background MC count for ranking')
    parser.add_argument('--output-dir', type=Path, default=Path('results'))
    parser.add_argument('--overwrite', action='store_true')
    args = parser.parse_args()
    try:
        run(args)
    except (ValueError, OSError, KeyError) as error:
        parser.error(str(error))


if __name__ == '__main__':
    main()

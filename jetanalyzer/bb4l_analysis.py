"""Reconstruct bb+4l events and count yields for the cut-optimization lesson."""

from dataclasses import dataclass
import gzip
import hashlib
from itertools import zip_longest
import json
import math
from pathlib import Path

import numpy as np

from jetanalyzer.hwsim_jets import herwig_statistics, read_events, selected_jets
from lheanalyzer.lhe_analyzer import invariant_mass
from lheanalyzer.lhe_tools import number

ROOT = Path(__file__).resolve().parents[1]
LEPTONS = ('Electrons', 'Positrons', 'Muons', 'antiMuons')
VARIABLES = ('m_bb', 'm_4l', 'm_ee', 'm_mumu', 'pt_bb', 'pt_4l', 'ht', 'n_jets', 'dr_bb')
OBJECTS = {'min_jet_pt_GeV': 25.0, 'max_abs_jet_eta': 2.5,
           'min_lepton_pt_GeV': 10.0, 'max_abs_lepton_eta': 2.5,
           'leptons': 'exactly one accepted isolated e-, e+, mu-, mu+',
           'b_jets': 'exactly two accepted truth b-jets'}


@dataclass
class EventSample:
    path: Path
    run: dict
    statistics: dict
    weights: np.ndarray
    values: dict
    stages: dict


def checksum(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def lepton_events(path):
    """HwSim stores the four charges/flavours in separate (E,px,py,pz) arrays."""
    import uproot
    branches = [prefix + name for name in LEPTONS for prefix in ('the', 'num')]
    with uproot.open(path) as root:
        if 'Data' not in root or set(branches) - set(root['Data'].keys()):
            raise ValueError('Missing HwSim lepton branches. Use the supplied SaveReconstructed setup.')
        for batch in root['Data'].iterate(branches, step_size=1000, library='np'):
            for i in range(len(batch['numElectrons'])):
                groups = []
                for name in LEPTONS:
                    n = int(batch['num' + name][i])
                    if not 0 <= n < 100:
                        raise ValueError('Invalid or full HwSim lepton array; possible truncation.')
                    vectors = batch['the' + name][i, :4, :n].T.copy()
                    if not np.isfinite(vectors).all() or np.any(vectors[:, 0] < 0):
                        raise ValueError('Invalid HwSim lepton momentum or energy.')
                    groups.append(selected_jets(vectors, 10., 2.5))
                yield groups


def read_sample(path):
    path = Path(path)
    run = json.loads(path.with_suffix('.json').read_text())
    if Path(run['root_file']).name != path.name or run['b_tag'] != 'GhostBHadrons':
        raise ValueError('The JSON must describe this ROOT file and GhostBHadrons truth tagging.')
    statistics = herwig_statistics(path.with_suffix('.out'))
    weights, four_leptons, two_bjets = [], [], []
    values = {name: [] for name in VARIABLES}
    for event, groups in zip_longest(read_events(path), lepton_events(path)):
        if event is None or groups is None:
            raise ValueError('Jet and lepton entry counts differ.')
        if event.weight <= 0:
            raise ValueError('This optimization lesson requires positive weights, as in the supplied samples.')
        b = selected_jets(event.b_jets, 25., 2.5)
        jets = b + selected_jets(event.non_b_jets, 25., 2.5)
        has_leptons = all(len(group) == 1 for group in groups)
        four_leptons.append(has_leptons)
        two_bjets.append(has_leptons and len(b) == 2)
        weights.append(event.weight)
        row = {name: math.nan for name in VARIABLES}
        row['n_jets'] = len(jets)
        row['ht'] = sum(math.hypot(j[1], j[2]) for j in jets)
        if len(b) == 2:
            pair = b[0] + b[1]
            row['m_bb'] = invariant_mass(*pair)
            row['pt_bb'] = math.hypot(pair[1], pair[2])
            eta = [math.asinh(j[3] / math.hypot(j[1], j[2])) for j in b]
            phi = [math.atan2(j[2], j[1]) for j in b]
            dphi = math.atan2(math.sin(phi[0]-phi[1]), math.cos(phi[0]-phi[1]))
            row['dr_bb'] = math.hypot(eta[0]-eta[1], dphi)
        if has_leptons:
            e_minus, e_plus, mu_minus, mu_plus = [group[0] for group in groups]
            four = e_minus + e_plus + mu_minus + mu_plus
            row['m_ee'] = invariant_mass(*(e_minus + e_plus))
            row['m_mumu'] = invariant_mass(*(mu_minus + mu_plus))
            row['m_4l'] = invariant_mass(*four)
            row['pt_4l'] = math.hypot(four[1], four[2])
        for name in values:
            values[name].append(row[name])
    n = len(weights)
    if n != run['requested_events'] or n != statistics['generated_events']:
        raise ValueError('Incomplete/mismatched run: ROOT, requested and generated counts must agree.')
    if n < 4:
        raise ValueError('Use at least four events to make training and validation subsets.')
    return EventSample(path, run, statistics, np.asarray(weights),
                       {name: np.asarray(v) for name, v in values.items()},
                       {'input': np.ones(n, dtype=bool),
                        'four_leptons': np.asarray(four_leptons),
                        'two_bjets': np.asarray(two_bjets)})


def compatible_samples(signal, background):
    for key in ('jet_algorithm', 'jet_radius', 'b_tag', 'mpi', 'common_card_sha256'):
        if signal.run[key] != background.run[key]:
            raise ValueError(f'Signal/background shower or object settings differ: {key}.')
    if signal.path.resolve() == background.path.resolve():
        raise ValueError('Supply separate signal and background ROOT files.')


def signal_point(run):
    """Read the actual source card, rather than allowing new parameter labels on old events."""
    path = ROOT / run['lhe_file']
    if not path.is_file() or checksum(path) != run['lhe_sha256']:
        raise ValueError('Download the original signal LHE (git lfs pull); its checksum must match the run JSON.')
    opener = gzip.open if path.suffix == '.gz' else open
    parameters, widths, block, inside = {}, {}, None, False
    with opener(path, 'rt') as stream:
        for line in stream:
            if '<slha>' in line.lower():
                inside = True
                continue
            if '</slha>' in line.lower():
                break
            if not inside:
                continue
            fields = line.split('#', 1)[0].split()
            if not fields:
                continue
            if fields[0].upper() == 'BLOCK':
                block = fields[1].upper()
            elif fields[0].upper() == 'DECAY':
                widths[int(fields[1])] = number(fields[2])
                block = None
            elif block in ('MASS', 'BSM'):
                parameters[(block, int(fields[0]))] = number(fields[1])
    try:
        c, s = parameters['BSM', 13], parameters['BSM', 14]
        if not math.isclose(c*c+s*s, 1., rel_tol=1e-6):
            raise ValueError('The signal card must satisfy ctheta^2 + stheta^2 = 1.')
        return {'m_eta0_GeV': parameters['MASS', 99925], 'theta_rad': math.atan2(s, c),
                'lambda_112_GeV': parameters['BSM', 16], 'lambda_122_GeV': parameters['BSM', 17],
                'ctheta': c, 'stheta': s, 'h_width_GeV': widths[25], 'eta0_width_GeV': widths[99925],
                'coupling_convention': 'lambda_112 = kap112, lambda_122 = kap122; cubic vertices -2 i lambda'}
    except KeyError as error:
        raise ValueError(f'Signal LHE is missing a required model input: {error}.') from error


def partition_masks(n, seed):
    """Split before any selection; each subset is normalised to the full luminosity."""
    if n < 4 or not isinstance(seed, int) or seed < 0:
        raise ValueError('Use at least four events and a non-negative integer split seed.')
    training = np.zeros(n, dtype=bool)
    training[np.random.default_rng(seed).permutation(n)[:n//2]] = True
    return {'training': training, 'validation': ~training}


def validate_cuts(cuts):
    if not isinstance(cuts, dict):
        raise ValueError('Cuts must be a JSON object, e.g. {"m_bb": [90, 150]}.')
    for name, bounds in cuts.items():
        if name not in VARIABLES:
            raise ValueError(f'Unknown observable {name!r}; choose from {", ".join(VARIABLES)}.')
        if not isinstance(bounds, list) or len(bounds) != 2:
            raise ValueError(f'{name}: provide [minimum, maximum], using null for no bound.')
        if any(v is not None and (not isinstance(v, (int, float)) or not math.isfinite(v) or v < 0)
               for v in bounds):
            raise ValueError(f'{name}: bounds must be finite non-negative numbers or null.')
        lo, hi = bounds
        if lo is not None and hi is not None and lo > hi:
            raise ValueError(f'{name}: minimum exceeds maximum.')
    return cuts


def selection_masks(sample, cuts):
    """Every new requirement is ANDed with the SAME events selected so far."""
    validate_cuts(cuts)
    stages = {name: mask.copy() for name, mask in sample.stages.items()}
    selected = stages['two_bjets'].copy()
    for name, (minimum, maximum) in cuts.items():
        values = sample.values[name]
        if minimum is not None:
            selected &= values >= minimum
        if maximum is not None:
            selected &= values <= maximum
        stages[name] = selected.copy()
    return stages


def yield_row(sample, selected, subset, luminosity_fb):
    if not math.isfinite(luminosity_fb) or luminosity_fb <= 0:
        raise ValueError('Luminosity must be finite and positive, in inverse femtobarns.')
    inclusive = math.fsum(sample.weights[subset])
    if inclusive <= 0:
        raise ValueError('An inclusive subset has no positive total weight.')
    weights = sample.weights[selected & subset]
    sumw, sumw2 = math.fsum(weights), math.fsum(w*w for w in weights)
    sigma = sample.statistics['cross_section_pb']
    # 1 fb^-1 = 1000 pb^-1. Never normalise by just the events that pass cuts.
    factor = 1000. * luminosity_fb * sigma / inclusive
    return {'mc_events': len(weights), 'sumw': sumw, 'sumw2': sumw2,
            'inclusive_mc_events': int(np.count_nonzero(subset)), 'inclusive_sumw': inclusive,
            'efficiency': sumw / inclusive, 'cross_section_pb': sigma * sumw / inclusive,
            'expected_events': factor * sumw, 'mc_error': factor * math.sqrt(sumw2),
            'effective_mc_events': sumw*sumw/sumw2 if sumw2 > 0 else 0.}


def score(signal, background, min_background_mc=10.):
    s, b = signal['expected_events'], background['expected_events']
    value = s / math.sqrt(b) if b > 0 else None
    reasons = []
    if b <= 0:
        reasons.append('zero_background_estimate')
    if background['effective_mc_events'] < min_background_mc:
        reasons.append('too_few_background_mc_events')
    if s <= 0:
        reasons.append('no_selected_signal')
    return {'S': s, 'B': b, 'S_over_sqrt_B': value, 'rankable': not reasons,
            'unranked_reasons': reasons, 'small_expected_B': b < 10., 'small_expected_S': s < 1.}

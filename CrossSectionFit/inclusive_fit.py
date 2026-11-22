"""Evaluate the 13 TeV inclusive loop-induced pp -> h eta0 cross-section fit."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

if __package__:
    from . import basis
else:
    import basis

DEFAULT_TABLE = Path(__file__).with_name("inclusive_fit_13tev.json")
LOWER = np.tril_indices(3)
DIAGONAL = np.array([0, 2, 5])


def cubic_slopes(x, values):
    """Fritsch–Butland shape-preserving slopes along the mass axis."""
    widths = np.diff(x)
    increments = np.diff(values, axis=0) / widths[:, None]
    slopes = np.zeros_like(values)
    if len(x) == 2:
        slopes[:] = increments[0]
        return slopes
    left, right = increments[:-1], increments[1:]
    same_sign = left * right > 0
    w1 = (2 * widths[1:] + widths[:-1])[:, None]
    w2 = (widths[1:] + 2 * widths[:-1])[:, None]
    with np.errstate(divide="ignore", invalid="ignore"):
        slopes[1:-1] = np.where(same_sign, (w1 + w2) / (w1 / left + w2 / right), 0)

    def endpoint(h0, h1, d0, d1):
        estimate = ((2*h0 + h1)*d0 - h0*d1) / (h0+h1)
        return np.where(estimate*d0 <= 0, 0, np.where((d0*d1 <= 0) & (abs(estimate) > 3*abs(d0)), 3*d0, estimate))

    slopes[0] = endpoint(widths[0], widths[1], increments[0], increments[1])
    slopes[-1] = endpoint(widths[-1], widths[-2], increments[-1], increments[-2])
    return slopes


def spline_slopes(x, values):
    """First derivatives of a not-a-knot cubic spline along the mass axis."""
    if len(x) < 4:
        return cubic_slopes(x, values)
    h = np.diff(x)
    d = np.diff(values, axis=0)/h[:, None]
    system = np.zeros((len(x), len(x)))
    rhs = np.zeros_like(values)
    for i in range(1, len(x)-1):
        system[i, i-1:i+2] = [h[i-1], 2*(h[i-1]+h[i]), h[i]]
        rhs[i] = 6*(d[i]-d[i-1])
    # Continuity of the third derivative at the first and last interior knots.
    system[0, :3] = [h[1], -h[0]-h[1], h[0]]
    system[-1, -3:] = [h[-1], -h[-1]-h[-2], h[-2]]
    curvature = np.linalg.solve(system, rhs)
    return np.vstack([d-h[:, None]*(2*curvature[:-1]+curvature[1:])/6,
                      d[-1]+h[-1]*(curvature[-2]+2*curvature[-1])/6])


class InclusiveFit:
    """Interpolate finite-width Gram matrices and evaluate the exact coupling dependence."""

    def __init__(self, masses, width_fractions, entries_pb, *, cubic_width=False, mass_slopes=cubic_slopes):
        self.cubic_width = cubic_width
        self.masses = np.asarray(masses, dtype=float)
        self.fractions = np.asarray(width_fractions, dtype=float)
        entries = np.asarray(entries_pb, dtype=float)
        if (self.masses.ndim != 1 or self.fractions.ndim != 1 or len(self.masses) < 2 or len(self.fractions) < 2
                or entries.shape != (len(self.masses), len(self.fractions), 6)
                or not np.all(np.isfinite(entries)) or not np.all(np.isfinite(self.masses))
                or not np.all(np.isfinite(self.fractions)) or np.any(self.masses <= 0) or np.any(self.fractions < 0)
                or np.any(np.diff(self.masses) <= 0) or np.any(np.diff(self.fractions) <= 0)):
            raise ValueError("Expected ordered positive masses and nonnegative widths with six finite entries at every node")
        self.log_masses = np.log(self.masses)
        features = []
        for mass_rows in entries:
            row = []
            for packed in mass_rows:
                gram = basis.matrix(packed)
                scales = np.sqrt(np.diag(gram))
                factor = np.linalg.cholesky(gram / np.outer(scales, scales))[LOWER]
                factor[DIAGONAL] = np.log(factor[DIAGONAL])
                row.append(np.r_[np.log(scales), factor])
            features.append(row)
        self.features = np.asarray(features).reshape(len(self.masses), -1)
        self.slopes = mass_slopes(self.log_masses, self.features)

    @classmethod
    def load(cls, path=DEFAULT_TABLE):
        data = json.loads(Path(path).read_text())
        if data.get("schema") != "inclusive-h-eta0-13tev-v1" or data.get("coupling_unit_gev") != 100:
            raise ValueError("Unexpected inclusive fit table or coupling normalization")
        return cls(data["masses_gev"], data["width_fractions"], data["entries_pb"])

    def matrix(self, mass, width_eta):
        if not self.masses[0] <= mass <= self.masses[-1]:
            raise ValueError(f"Eta mass must be in [{self.masses[0]:g}, {self.masses[-1]:g}] GeV")
        ratio = width_eta / mass
        if not max(0, self.fractions[0]-1e-15) <= ratio <= self.fractions[-1]+1e-15:
            raise ValueError(f"Gamma_eta / m_eta must be in [{self.fractions[0]:g}, {self.fractions[-1]:g}]")
        ratio = float(np.clip(ratio, self.fractions[0], self.fractions[-1]))
        i = min(np.searchsorted(self.masses, mass, side="right")-1, len(self.masses)-2)
        h = self.log_masses[i+1] - self.log_masses[i]
        t = (math.log(mass) - self.log_masses[i]) / h
        f = ((1+2*t)*(1-t)**2 * self.features[i] + t*(1-t)**2*h * self.slopes[i]
             + t*t*(3-2*t) * self.features[i+1] + t*t*(t-1)*h * self.slopes[i+1])
        width_rows = f.reshape(len(self.fractions), 9)
        j = min(np.searchsorted(self.fractions, ratio, side="right")-1, len(self.fractions)-2)
        w = (ratio - self.fractions[j]) / (self.fractions[j+1] - self.fractions[j])

        def gram(features):
            scales = np.exp(features[:3])
            lower = np.zeros((3, 3))
            lower[LOWER] = features[3:]
            np.fill_diagonal(lower, np.exp(np.diag(lower)))
            factor = scales[:, None] * lower
            return factor @ factor.T

        chord = (1-w)*gram(width_rows[j]) + w*gram(width_rows[j+1])
        if not self.cubic_width or len(self.fractions) < 4 or w == 0 or w == 1:
            return chord
        # The propagators are smooth in width above the two-body threshold. Use four
        # neighbouring widths for the cubic and anchor its positivity to the linear chord.
        start = max(0, min(j-1, len(self.fractions)-4))
        knots = self.fractions[start:start+4]
        cubic = np.zeros((3, 3))
        for k, knot in enumerate(knots):
            other = np.delete(knots, k)
            weight = np.prod((ratio-other)/(knot-other))
            cubic += weight*gram(width_rows[start+k])
        floor = 1e-8
        try:
            np.linalg.cholesky(cubic-floor*chord)
            return cubic
        except np.linalg.LinAlgError:
            lower = np.linalg.cholesky(chord)
            relative = np.linalg.solve(lower, np.linalg.solve(lower, cubic).T)
            lowest = np.linalg.eigvalsh((relative+relative.T)/2)[0]
            fraction = (1-floor)/(1-lowest)
            return chord + fraction*(cubic-chord)

    def sigma_pb(self, mass, width_eta, sintheta, lambda112, lambda122):
        if not (0 <= sintheta <= .2 and 0 <= lambda112 <= 1000 and 0 <= lambda122 <= 1000):
            raise ValueError("Use sin(theta) in [0, 0.2] and both cubic couplings in [0, 1000] GeV")
        u = basis.vector(sintheta, lambda112, lambda122)
        return float(u @ self.matrix(mass, width_eta) @ u)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", type=float, required=True, help="Eta mass in GeV")
    parser.add_argument("--width", type=float, required=True, help="Fixed eta width in GeV")
    parser.add_argument("--sintheta", type=float, required=True)
    parser.add_argument("--lambda112", type=float, required=True, help="Cubic coupling in GeV")
    parser.add_argument("--lambda122", type=float, required=True, help="Cubic coupling in GeV")
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    args = parser.parse_args()
    try:
        fit = InclusiveFit.load(args.table)
        rate = fit.sigma_pb(args.mass, args.width, args.sintheta, args.lambda112, args.lambda122)
    except ValueError as exc:
        parser.error(str(exc))
    partial = basis.identical_scalar_width(args.mass, 125, args.lambda112)
    print(json.dumps({"sigma_pb": rate, "sigma_fb": 1000*rate, "width_eta_to_hh_gev": partial,
                      "eta_to_hh_exceeds_input_width": partial > args.width*(1+1.e-10)}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

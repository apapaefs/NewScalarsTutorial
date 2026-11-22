"""Binned loop-induced gg -> h eta0 spectra at 13 TeV, with on-shell final scalars."""
import argparse
import json
from pathlib import Path

import numpy as np

if __package__:
    from . import basis
    from .inclusive_fit import InclusiveFit, spline_slopes
else:
    import basis
    from inclusive_fit import InclusiveFit, spline_slopes

DEFAULT_TABLE = Path(__file__).with_name("differential_fit_13tev.json")
MASS_OFFSETS = [0, 25, 50, 100, 200, 350, 600, 1000]
PT_LOWER = [0, 25, 50, 100, 150, 250, 400, 650]
BINNING = {"m_h_eta": MASS_OFFSETS, "pt_h": PT_LOWER}
MH = 125.
ENERGY = 13000.


def edges_gev(observable, mass):
    if observable == "m_h_eta":
        return np.r_[mass + MH + np.asarray(MASS_OFFSETS), ENERGY]
    if observable == "pt_h":
        pmax = np.sqrt((ENERGY**2 - (MH+mass)**2) * (ENERGY**2 - (MH-mass)**2)) / (2*ENERGY)
        return np.r_[PT_LOWER, pmax]
    raise ValueError("Choose m_h_eta or pt_h")


class DifferentialFit:
    def __init__(self, table):
        if (table.get("schema") != "differential-h-eta0-13tev-v1" or table.get("bin_lower_edges") != BINNING
                or table.get("coupling_unit_gev") != 100 or table.get("width_h_gev") != .0041):
            raise ValueError("Unexpected differential table, binning or coupling normalization")
        self.masses = table["masses_gev"]
        self.fractions = table["width_fractions"]
        self.bins = {}
        totals = []
        for name, lower in BINNING.items():
            entries = np.asarray(table["entries_pb"][name])
            if entries.shape != (len(self.masses), len(self.fractions), len(lower), 6):
                raise ValueError(f"Incomplete bin matrices for {name}")
            self.bins[name] = [InclusiveFit(self.masses, self.fractions, entries[:, :, i, :],
                                           cubic_width=True, mass_slopes=spline_slopes)
                               for i in range(len(lower))]
            totals.append(entries.sum(axis=2))
        if not np.allclose(*totals, rtol=5e-13, atol=1e-22):
            raise ValueError("The two input histograms must integrate to the same coupling matrix")
        self.total = InclusiveFit(self.masses, self.fractions, totals[0], cubic_width=True, mass_slopes=spline_slopes)

    @classmethod
    def load(cls, path=DEFAULT_TABLE):
        return cls(json.loads(Path(path).read_text()))

    def matrices(self, observable, mass, width_eta):
        if observable not in self.bins:
            raise ValueError("Choose m_h_eta or pt_h")
        if not np.isfinite(width_eta) or width_eta < 0:
            raise ValueError("The fixed eta width must be finite and nonnegative")
        bins = np.array([b.matrix(mass, width_eta) for b in self.bins[observable]])
        # Map both bin sums to the same interpolated total. The congruence keeps every
        # bin positive and quadratic in the couplings, including at interference minima.
        source = np.linalg.cholesky(bins.sum(axis=0))
        target = np.linalg.cholesky(self.total.matrix(mass, width_eta))
        transform = np.linalg.solve(source.T, target.T).T
        return transform @ bins @ transform.T

    def spectrum(self, observable, mass, width_eta, sintheta, lambda112, lambda122):
        if not (0 <= sintheta <= .2 and 0 <= lambda112 <= 1000 and 0 <= lambda122 <= 1000):
            raise ValueError("Use sin(theta) in [0, 0.2] and cubic couplings in [0, 1000] GeV")
        u = basis.vector(sintheta, lambda112, lambda122)
        rates = u @ self.matrices(observable, mass, width_eta) @ u
        edges = edges_gev(observable, mass)
        total = float(rates.sum())
        return {"edges_gev": edges.tolist(), "bin_pb": rates.tolist(), "total_pb": total,
                "density_pb_per_gev": (rates / np.diff(edges)).tolist(),
                "bin_fractions": (rates / total).tolist() if total else None}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass", type=float, required=True, help="Eta pole mass in GeV")
    parser.add_argument("--width", type=float, required=True, help="Fixed eta width in GeV")
    parser.add_argument("--sintheta", type=float, required=True)
    parser.add_argument("--lambda112", type=float, required=True, help="Cubic coupling in GeV")
    parser.add_argument("--lambda122", type=float, required=True, help="Cubic coupling in GeV")
    parser.add_argument("--observable", choices=[*BINNING, "both"], default="both")
    parser.add_argument("--table", type=Path, default=DEFAULT_TABLE)
    args = parser.parse_args()
    fit = DifferentialFit.load(args.table)
    try:
        spectra = {kin: fit.spectrum(kin, args.mass, args.width, args.sintheta, args.lambda112, args.lambda122)
                   for kin in (BINNING if args.observable == "both" else [args.observable])}
    except ValueError as exc:
        parser.error(str(exc))
    partial = basis.identical_scalar_width(args.mass, MH, args.lambda112)
    print(json.dumps(dict(mass_eta_gev=args.mass, width_eta_gev=args.width, width_h_gev=.0041,
                          sintheta=args.sintheta, lambda112_gev=args.lambda112, lambda122_gev=args.lambda122,
                          width_eta_to_hh_gev=partial, eta_to_hh_exceeds_input_width=partial > args.width*(1+1e-10),
                          spectra=spectra), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

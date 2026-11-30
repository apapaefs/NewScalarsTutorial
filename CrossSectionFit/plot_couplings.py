"""Plot the 13 TeV gluon-fusion rate as a function of the two cubic couplings."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm
import numpy as np

if __package__:
    from .differential_fit import DifferentialFit
else:
    from differential_fit import DifferentialFit


def scan_couplings(fit, mass, width, sintheta, lambda112_values, lambda122_values):
    """Return production rates in fb for a common width or one width per lambda112."""
    widths = np.broadcast_to(width, (len(lambda112_values),))
    # Matplotlib reads rows along the vertical axis and columns along the horizontal axis.
    sigma_fb = np.empty((len(lambda122_values), len(lambda112_values)))
    for row, lambda122 in enumerate(lambda122_values):
        for col, lambda112 in enumerate(lambda112_values):
            sigma_fb[row, col] = 1000 * fit.total.sigma_pb(mass, widths[col], sintheta, lambda112, lambda122)
    return sigma_fb


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sintheta", type=float, default=0.1, help="Fixed sine of the mixing angle")
    args = parser.parse_args()
    if not 0 <= args.sintheta <= 0.2:
        parser.error("--sintheta must be between 0 and 0.2")

    mass, width = 350.0, 1.925  # GeV
    lambda112_values = np.linspace(0, 120, 61)   # GeV, horizontal axis
    lambda122_values = np.linspace(0, 500, 101)  # GeV, vertical axis
    fit = DifferentialFit.load()
    sigma_fb = scan_couplings(fit, mass, width, args.sintheta, lambda112_values, lambda122_values)

    # Use the same rate intervals for the two mixing angles in the exercise.
    levels = [0, 0.025, 0.05, 0.075, 0.09, 0.10, 0.15, 0.25, 0.4, 0.65, 1.1]
    cmap = plt.get_cmap("cividis")
    fig, ax = plt.subplots(figsize=(7.3, 5.3), layout="constrained")
    bands = ax.contourf(lambda112_values, lambda122_values, sigma_fb, levels=levels,
                        cmap=cmap, norm=BoundaryNorm(levels, cmap.N, extend="max"), extend="max")
    if sigma_fb.min() < 0.15 < sigma_fb.max():
        line = ax.contour(lambda112_values, lambda122_values, sigma_fb, levels=[0.15],
                          colors="#181b22", linewidths=1.3)
        ax.clabel(line, fmt="%.2f fb", fontsize=9)
    ax.plot(40, 100, "o", markerfacecolor="white", markeredgecolor="#181b22", markersize=6,
            label=r"$(40,100)$ GeV")
    ax.legend(loc="upper right", framealpha=1)
    ax.set(xlabel=r"$\lambda_{112}$ [GeV]", ylabel=r"$\lambda_{122}$ [GeV]")
    ax.set_title(r"13 TeV gluon fusion  $pp\to h\,h_2$" + "\n" +
                 rf"$m_{{h_2}}={mass:g}$ GeV,  $\Gamma_{{h_2}}={width:g}$ GeV,  $\sin\theta={args.sintheta:g}$")
    fig.colorbar(bands, ax=ax, ticks=levels, format="%g", label=r"Production cross section $\sigma$ [fb]")

    path = Path("results/fit_contours") / f"couplings_sin{args.sintheta:g}.png"
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(f"Saved {path}")


if __name__ == "__main__":
    main()

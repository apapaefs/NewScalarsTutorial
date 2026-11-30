"""Plot S/sqrt(B) across the two cubic couplings using the student's validated cuts."""
import argparse
import csv
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

if __package__:
    from .basis import identical_scalar_width
    from .differential_fit import DifferentialFit, MH
    from .plot_couplings import scan_couplings
else:
    from basis import identical_scalar_width
    from differential_fit import DifferentialFit, MH
    from plot_couplings import scan_couplings


def load_validation(summary_path, cuts_path):
    report = json.loads(summary_path.read_text())
    winner = json.loads(cuts_path.read_text())
    if not isinstance(report, dict) or report.get("partition") != "validation" or not report.get("cutflow"):
        raise ValueError("Use the validation summary.json made by exercise 4 of the cut lesson.")
    if not isinstance(winner, dict) or not winner.get("cuts") or not winner.get("provenance"):
        raise ValueError("Use the best_cuts.json saved by the training scan.")
    if report.get("cuts") != winner["cuts"] or report.get("provenance") != winner["provenance"]:
        raise ValueError("The validation run must use the saved cuts, ROOT inputs and split from this scan.")
    return report


def project_yields(fit, point, signal_ref, background, lambda112_values, lambda122_values):
    """Use the production and ZZ branching ratios to transfer the measured signal yield."""
    if not math.isfinite(background) or background <= 0:
        raise ValueError("S/sqrt(B) needs a positive selected background yield. Check the validation cutflow.")
    if not math.isfinite(signal_ref) or signal_ref < 0:
        raise ValueError("The selected signal yield must be finite and nonnegative.")
    mass, sintheta = point["m_eta0_GeV"], point["stheta"]
    width_ref = point["eta0_width_GeV"]
    lambda112_ref, lambda122_ref = point["lambda_112_GeV"], point["lambda_122_GeV"]
    if not math.isfinite(point["ctheta"]) or point["ctheta"] <= 0:
        raise ValueError("The production fit uses the positive-cos(theta) branch.")
    hh_ref = identical_scalar_width(mass, MH, lambda112_ref)
    if not math.isfinite(width_ref) or width_ref <= hh_ref:
        raise ValueError("The reference eta0 width must leave a positive width for the ZZ channel.")
    sigma_ref_fb = 1000 * fit.total.sigma_pb(mass, width_ref, sintheta, lambda112_ref, lambda122_ref)
    if not math.isfinite(sigma_ref_fb) or sigma_ref_fb <= 0:
        raise ValueError("The reference production cross section must be positive for this projection.")

    # Only eta0 -> hh changes the total width in this two-body model at fixed mass and mixing.
    hh_widths = np.array([identical_scalar_width(mass, MH, coupling) for coupling in lambda112_values])
    eta_widths = width_ref + (hh_widths - hh_ref)
    sigma_fb = scan_couplings(fit, mass, eta_widths, sintheta, lambda112_values, lambda122_values)

    # One branching ratio per column. S_ref already includes luminosity, decays and all cuts.
    zz_ratio = width_ref / eta_widths
    signal = signal_ref * (sigma_fb / sigma_ref_fb) * zz_ratio
    return eta_widths, sigma_fb, signal, signal / math.sqrt(background)


def save_plot(path, x, y, scores, report):
    point = report["signal_point"]
    final = report["cutflow"][-1]
    benchmark = final["S"] / math.sqrt(final["B"])
    fig, ax = plt.subplots(figsize=(7.4, 5.2), layout="constrained")
    colors = ax.pcolormesh(x, y, scores, shading="gouraud", cmap="viridis",
                           vmin=0, vmax=scores.max() if scores.max() > 0 else 1, rasterized=True)
    bar = fig.colorbar(colors, ax=ax, label=r"Projected $S/\sqrt{B}$")
    if scores.max() == 0:
        bar.set_ticks([0])
    if scores.min() < benchmark < scores.max():
        ax.contour(x, y, scores, levels=[benchmark], colors="white", linestyles="--", linewidths=1.4)
    # Exercise: add your second contour here.
    ax.plot(point["lambda_112_GeV"], point["lambda_122_GeV"], "o", markerfacecolor="white",
            markeredgecolor="#202830", label=rf"Validation point  $S/\sqrt{{B}}={benchmark:.3g}$")
    ax.legend(loc="upper right", framealpha=1)
    ax.set(xlabel=r"$\lambda_{112}$ [GeV]", ylabel=r"$\lambda_{122}$ [GeV]",
           title=r"$b\bar b + 4\ell$ at 13 TeV with fixed signal efficiency" + "\n" +
                 rf"$m_{{\eta^0}}={point['m_eta0_GeV']:g}$ GeV,  $\sin\theta={point['stheta']:g}$,  "
                 rf"$\mathcal{{L}}={report['luminosity_fb']:g}$ fb$^{{-1}}$")
    for suffix in (".png", ".pdf"):
        fig.savefig(path.with_suffix(suffix), dpi=160)
    plt.close(fig)


def run(summary_path, cuts_path, output_dir):
    report = load_validation(summary_path, cuts_path)
    point = report["signal_point"]
    final = report["cutflow"][-1]       # Expected events AFTER the full selection
    signal_ref, background = final["S"], final["B"]
    # Include the student's reference point exactly, even between regular grid points.
    x_ref, y_ref = point["lambda_112_GeV"], point["lambda_122_GeV"]
    x = np.union1d(np.linspace(0, max(200, x_ref), 41), [x_ref])
    y = np.union1d(np.linspace(0, max(500, y_ref), 51), [y_ref])
    widths, sigma_fb, signal, scores = project_yields(DifferentialFit.load(), point, signal_ref, background, x, y)

    destination = output_dir if output_dir is not None else summary_path.parent / "coupling_plane"
    destination.mkdir(parents=True, exist_ok=True)
    path = destination / "significance_plane"
    with path.with_suffix(".csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["lambda112_GeV", "lambda122_GeV", "eta_width_GeV", "sigma_prod_fb",
                         "BR_ZZ_over_ref", "S", "B", "S_over_sqrt_B"])
        for row, lambda122 in enumerate(y):
            for col, lambda112 in enumerate(x):
                writer.writerow([lambda112, lambda122, widths[col], sigma_fb[row, col],
                                 point["eta0_width_GeV"] / widths[col], signal[row, col], background, scores[row, col]])
    save_plot(path, x, y, scores, report)

    print("Frozen cuts:", json.dumps(report["cuts"]))
    print(f"Validation point ({x_ref:g}, {y_ref:g}) GeV at {report['luminosity_fb']:g} fb^-1: "
          f"S={signal_ref:.6g}, B={background:.6g}, S/sqrt(B)={signal_ref/math.sqrt(background):.6g}")
    effective_mc = final["background"]["effective_mc_events"]
    if effective_mc < report["min_background_effective_mc_events"]:
        print(f"Only {effective_mc:g} effective background MC events passed validation. "
              "The background estimate has a large simulation uncertainty.")
    print(f"Saved the plot (PNG and PDF) and the grid (CSV) in {destination}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("summary", type=Path, help="summary.json from the validation run with frozen cuts")
    parser.add_argument("best_cuts", type=Path, help="matching best_cuts.json from the training scan")
    parser.add_argument("--output-dir", type=Path, help="default: coupling_plane beside the validation summary")
    args = parser.parse_args()
    try:
        run(args.summary, args.best_cuts, args.output_dir)
    except (OSError, KeyError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

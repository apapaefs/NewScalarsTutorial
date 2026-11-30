# Where do the cubic couplings suppress scalar-pair production?

> **Important — repeat this in every new terminal or SSH session:**
> [Load and check the tutorial environment](environment.md) before running commands.
> Use `python` from that environment for the exercises.

In this 15-minute exercise, use the 13 TeV gluon-fusion fit for $pp\to h h_2$,
where $h_2$ is the particle called `eta0` in MadGraph. You will plot the
inclusive production cross section for two on-shell scalars before their decays. Throughout
the first plot, fix $m_{h_2}=350$ GeV, $\Gamma_{h_2}=1.925$ GeV and
$\sin\theta=0.1$. The width is 0.55% of the mass. The fit uses $m_h=125$ GeV
and $\Gamma_h=4.1$ MeV.

## 1. Check one point against MadEvent

Use the [Python environment for this lesson](environment.md#python-only-lessons).
Run this block in a terminal from the `NewScalarsTutorial` directory.

```bash
python - <<'PY'
from CrossSectionFit.differential_fit import DifferentialFit

fit = DifferentialFit.load()
sigma_pb = fit.total.sigma_pb(mass=350, width_eta=1.925, sintheta=0.1,
                              lambda112=40, lambda122=100)
print(f"{1000 * sigma_pb:.7f} fb")
PY
```

You should get **0.0895233 fb**. An independent MadEvent run gave
**0.089409 ± 0.000126 fb** at the same point. Calculate
$(\sigma_\mathrm{fit}-\sigma_\mathrm{MC})/\delta\sigma_\mathrm{MC}$.
Do the values agree within the quoted Monte Carlo integration uncertainty?

## 2. Plot the two couplings

```bash
python CrossSectionFit/plot_couplings.py
python CrossSectionFit/plot_couplings.py --sintheta 0.05
```

Open `results/fit_contours/couplings_sin0.1.png` and `couplings_sin0.05.png`
in the same directory. Both plots use the same colour scale. The circle marks
$(\lambda_{112},\lambda_{122})=(40,100)$ GeV.

1. On the first plot, follow the lower edge where $\lambda_{122}=0$.
   Estimate $\lambda_{112}$ at the minimum. How does its position change when
   you halve $\sin\theta$? Zoom in by changing `lambda112_values` in the
   plotting script, and use `fit.total.sigma_pb` to check your estimates.
2. Read off two different coupling pairs on the **0.15 fb** contour. Could
   this rate alone distinguish them? Explain how interference between the box
   and triangle amplitudes allows the rate to fall as a coupling increases.

Hand in both plots, your numerical benchmark check and your answers. The
[plotting script](../CrossSectionFit/plot_couplings.py) shows how to build the grid.

Next, combine this fit with your optimized cuts to plot the expected
$S/\sqrt{B}$ across the two couplings. [Continue to the coupling-plane exercise](significance_plane.md).

# Plot the score of your optimized cuts in the cubic-coupling plane

> **Important — load the tutorial environment in every new terminal or SSH session.**
> Use its `python` for this exercise. [Load and check Python](environment.md#python-only-lessons).

How does your $b\bar b+4\ell$ selection perform if the cubic couplings change?
In about **25 minutes**, use the 13 TeV production fit and the cuts you already
chose to make a map of $S/\sqrt B$. Each point uses the same cuts, luminosity,
$\eta^0$ mass and mixing angle. The classroom signal sample has
$m_{\eta^0}=400$ GeV and $\sin\theta=0.2$.

## 1. Calculate the score at your simulated point

Open **the last row** of `results/cut_validation/cutflow.csv` from the cut
lesson. Write down the expected yields `S` and `B` and calculate $S/\sqrt B$.
Call these yields $S_0$ and $B_0$. They already include the decays, the cut
efficiencies and the luminosity. With the example cuts at $3000$ fb$^{-1}$,
$S_0=0.113754$ and $B_0=1.048608$, giving **0.111086**. Your own cuts can give
different values. [Make the validation cutflow in exercise 4](cut_optimization.md#4-freeze-the-cuts-and-check-them-15-minutes).

## 2. Make the map

Use the saved winner from training and the summary from applying it to your
validation events. If you chose different output tags, substitute your own
paths. Run this command **in a terminal from `NewScalarsTutorial`**.

<!-- student-command: significance_plane -->
```bash
python CrossSectionFit/plot_significance.py results/cut_validation/summary.json results/cut_scan/best_cuts.json
```

Open `results/cut_validation/coupling_plane/significance_plane.png`. Read
$\lambda_{112}$ on the horizontal axis and $\lambda_{122}$ on the vertical
axis, both in GeV. The circle marks your simulated point, $(100,100)$ GeV for
the classroom sample. Check its score against your calculation. Follow the
dashed line to find a different coupling pair that gives the same score.

The program estimates the yield at each pair $\lambda=(\lambda_{112},\lambda_{122})$
using two ratios. The first tells you how often the scalars are produced.
The second tells you how often $\eta^0$ decays to $ZZ$.

$$
S(\lambda) \simeq S_0\,
\frac{\sigma_{\rm fit}(\lambda)}{\sigma_{\rm fit}(\lambda_0)}
\frac{{\rm BR}_{ZZ}(\lambda)}{{\rm BR}_{ZZ}(\lambda_0)},
\qquad B(\lambda)=B_0 .
$$

Here $\lambda_0$ denotes your simulated point. Both ratios equal one there.
The background sample and its selection are the same everywhere on the map.
If your validation sample gives $B_0=0$, the score is undefined. You need a
larger background sample to estimate it with those cuts.
For the signal, we **assume the measured cut efficiency also holds at the other
couplings**. Interference can change the Higgs momentum distribution, so this
approximation could be tested by applying the same cuts to events generated
at a second point.

<details>
<summary>How does the branching fraction change?</summary>

At fixed mass and mixing, the partial width into $ZZ$ stays constant in the
tutorial model. Changing $\lambda_{112}$ changes the competing $\eta^0\to hh$
partial width. The code replaces that one contribution in the total width,
$\Gamma_\eta=\Gamma_{\eta,0}+(\Gamma_{hh}-\Gamma_{hh,0})$, and evaluates the
production fit at the updated width. The $ZZ$ branching ratio relative to the
reference point is then $\Gamma_{\eta,0}/\Gamma_\eta$. At 400 GeV, varying
$\lambda_{122}$ alone changes production and leaves these widths fixed.
The $h\to b\bar b$ and $Z$ decay probabilities are already included in $S_0$.
Both evaluations of the production fit use its 4.1 MeV Higgs propagator width.
[Model decay channels](physics.md#four-lepton-decay-exercise) and
[scalar-pair partial width, Eq. (5.11)](https://doi.org/10.1140/epjc/s10052-019-6955-5).

</details>

## 3. Check a second point and add a contour

1. Open `significance_plane.csv` beside the plot. Compare the rows for
   $(100,100)$ and $(50,100)$ GeV. Divide their fitted rates (`sigma_prod_fb`,
   new point over reference), multiply by the new row's `BR_ZZ_over_ref` and
   by your $S_0$. Divide by $\sqrt{B_0}$ and check against `S_over_sqrt_B`.
   Which of the two ratios explains most of the change?
2. Mark the points where the score improves by **50%**. In `save_plot()`,
   at the comment `# Exercise: add your second contour here.`, insert the
   following lines. [Open the plotting script](../CrossSectionFit/plot_significance.py).

```python
    target = 1.5 * benchmark
    if scores.min() < target < scores.max():
        ax.contour(x, y, scores, levels=[target], colors="black", linewidths=1.5)
```

Run the same terminal command again. Use the colour scale to tell which side
of the new contour exceeds your target. If the grid never crosses the target,
give the range of scores you found in the CSV. If a classmate's cuts give a
different $S_0/\sqrt{B_0}$, would you expect your **relative** 50% contours to
move under the fixed-efficiency assumption?

**Hand in** the plot with your extra contour, your cuts, and the two numerical
checks. Treat the colours as projected cut scores. The example has about one
expected background event from the simulated $b\bar bZZ$ process. A discovery
estimate would require a counting likelihood and uncertainties for all relevant
backgrounds. [Statistical interpretation](cut_optimization.md#4-freeze-the-cuts-and-check-them-15-minutes).

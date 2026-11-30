# Choosing cuts and estimating sensitivity in bb + four leptons

> **Important — repeat this in every new terminal or SSH session:**
> [Load and check the tutorial environment](environment.md#herwig-and-jet-lessons-on-timur) before running commands.
> Use `python` from that environment for the exercises.

We now combine the reconstructed objects from [the jet lesson](jets.md) into
one analysis. The aim is to choose cuts that improve **S/sqrt(B)**, where **S**
and **B** are the expected signal and background event counts after all cuts.
There are four exercises, about **75–90 minutes**, after preparing the showers.
All commands run in a **terminal**, from `NewScalarsTutorial`.

## Prepare enough events

On **Timur**, use `module load herwig`, then
`export PATH="$PWD/.venv/bin:$PATH"`. Install `requirements-jets.txt` as in the
previous lesson. For optimization, shower more than the initial 1,000 events:

```bash
python scripts/prepare_herwig.py samples/gg_h_eta0_bb2e2mu_10000.lhe.gz optimization_signal --events 8000 --seed 33001
Herwig read Work/herwig/optimization_signal.in
Herwig run Work/herwig/optimization_signal.run
python scripts/prepare_herwig.py samples/pp_bbzz_2e2mu_50000.lhe.gz optimization_background --events 40000 --seed 33002
Herwig read Work/herwig/optimization_background.in
Herwig run Work/herwig/optimization_background.run
```

Start these before class if needed. Each request leaves some input events in
reserve if a shower attempt fails. If you already made equivalent runs, use
their filenames below; keep each `.json` and `.out` beside its `.root`.
The 1,000-event files are fine for testing the commands, but give very few
background events after tight cuts. Keep the original signal LHE available:
the analyser reads its model parameters and verifies its recorded checksum.

## 1. Look at the distributions (20 minutes)

<!-- student-command: optimization_baseline -->
```bash
python jetanalyzer/optimize_bb4l.py Work/herwig/optimization_signal.root Work/herwig/optimization_background.root cut_baseline --luminosity-fb 3000
```

The initial object selection requires exactly one accepted isolated electron, positron, muon
and antimuon with pT >= 10 GeV and |eta| < 2.5, and exactly two truth b-jets
with pT >= 25 GeV and |eta| < 2.5. These are the HwSim particle collections;
there is no detector simulation or experimental b-tagging efficiency.

Open `results/cut_baseline/shape_m_bb.pdf`, `shape_m_4l.pdf` and `shape_pt_bb.pdf`.
Here pT(bb) is the transverse momentum of the **sum** of the two jet
four-momenta. There are also HT (the sum of all accepted jet pT values) and
jet-count plots. Shapes have unit area including underflow and overflow:
events outside the plotted range, recorded in `summary.json`.
The corresponding `yield_*.pdf` files show **expected events per GeV** (or per
bin for jet counts), on a
logarithmic vertical scale, without artificially enlarging the signal.

**Before trying cuts:** write down a useful range for each mass and a possible
minimum pT(bb). Explain which features separate signal from background.

The program randomly divides each input into two disjoint halves using a fixed
seed. You see only the **training half** for now. The **validation half** is
saved for exercise 4, so a lucky fluctuation in training can be checked later.

## 2. Apply several cuts and calculate S and B (25 minutes)

Open `cards/analysis/bb4l_cuts.json`. The supplied example is:

```json
{
  "m_bb": [90, 150],
  "m_4l": [350, 450],
  "pt_bb": [50, null]
}
```

Each pair is `[minimum, maximum]`, with inclusive endpoints. Masses and pT
are in GeV; `null` means no bound. **An event must pass every requirement.**

<!-- student-command: optimization_selected -->
```bash
python jetanalyzer/optimize_bb4l.py Work/herwig/optimization_signal.root Work/herwig/optimization_background.root cut_selected --cuts cards/analysis/bb4l_cuts.json
```

Read `results/cut_selected/cutflow.csv`. Each row adds one requirement to the
previous row. Compare the final distributions with exercise 1. The program
applies identical cuts to signal and background, using the event records in
`events.csv`. It does not multiply efficiencies read from separate histograms:
the observables can be correlated.

For each sample, the calculation is

```text
efficiency = sum of weights passing ALL cuts / sum of ALL input weights
expected events = 1000 × luminosity [fb^-1] × cross section [pb] × efficiency
S = expected signal events
B = expected background events
score = S / sqrt(B)
```

The factor 1000 converts fb^-1 to pb^-1. With equal weights, efficiency is
simply the selected Monte Carlo count divided by the input Monte Carlo count.
**Use each sample's own cross section and denominator.** Here the denominator
is all events in the chosen half, before object or analysis cuts. Each half
estimates the yield for the full luminosity; do not add the two halves' yields.
The final Herwig cross sections already include the specified decays.

For the calculation, take `signal_cross_section_pb` and
`background_cross_section_pb` from the **input row** of `cutflow.csv`;
later rows give cross sections after cuts. The columns `signal_mc_events`
and `background_mc_events` count simulated records. The columns `S` and `B`
give the expected counts at your chosen luminosity.

**Exercise:** reproduce the last row's S, B and S/sqrt(B) with a calculator.
Then change one bound and rerun with a new output tag. As an extra cut, add
`"ht": [0, 500]` after the pT line, adding a comma between the entries.
Does the extra cut improve the score? Explain why losing more background than
signal in absolute event count is not sufficient to guarantee an improvement.

Use **3000 fb^-1** throughout these exercises, or pass the same
`--luminosity-fb` value to every command. This is an illustrative luminosity
applied to the existing **13 TeV** samples. Their inclusive rates imply about
**0.319 signal events and 1311 background events before any cuts**. Fractions
are allowed for expected counts. Cuts reduce S: this benchmark teaches the
method, but its small signal rate cannot be rescued by cuts alone.

## 3. Scan a small grid of cuts (20 minutes)

Open `cards/analysis/bb4l_scan.json`. It tries three bb windows, three
four-lepton windows and three pT(bb) thresholds: **3 × 3 × 3 = 27 combinations**.
Choose a small set of ranges motivated by your plots, then run:

<!-- student-command: optimization_scan -->
```bash
python jetanalyzer/optimize_bb4l.py Work/herwig/optimization_signal.root Work/herwig/optimization_background.root cut_scan --scan cards/analysis/bb4l_scan.json
```

Read `scan.csv` and `scan.pdf`. The program compares the **combined selection**
for each trial and writes the best supported choice to `best_cuts.json`.
This is the maximum among your tested choices, not a proof of a global optimum.

The scan requires at least **10 effective simulated background events** after
cuts. For these equal-weight files this is just 10 simulated events. A trial
with fewer is labelled and excluded from ranking. If no trial qualifies,
broaden the ranges or simulate more background; the program reports that it
cannot choose an optimum. A zero background estimate gives **undefined**
S/sqrt(B), never infinity. Zero events in a finite simulation do not establish
that the physical background is absent.

**Exercise:** compare the best scan result with your manual choice. Record
the improvement in S/sqrt(B), the remaining signal fraction and the background
MC count. Explain why three independent one-variable optimizations need not
give the same answer as this joint scan.

## 4. Freeze the cuts and check them (15 minutes)

Use the saved winner once on the validation half:

<!-- student-command: optimization_validation -->
```bash
python jetanalyzer/optimize_bb4l.py Work/herwig/optimization_signal.root Work/herwig/optimization_background.root cut_validation --cuts results/cut_scan/best_cuts.json --partition validation
```

Keep the ROOT files and split seed unchanged; the saved selection checks both.
Compare the training and validation efficiencies and scores. If validation
has little background MC, report that limitation and obtain more simulation.
Changing cuts in response to this result makes validation part of training;
a new independent check would then be needed.

`mc_error` describes the finite **simulation** sample. It is different from
sqrt(B), which approximates the background counting fluctuation in data.
S/sqrt(B) is useful as a simple optimization score when the background is
well determined. Its Gaussian significance interpretation needs sufficiently
large counts and S small compared with B. The tables flag small expected
yields; the ten-MC-event rule does not fix that limitation. A future physics
analysis needs Poisson likelihoods, systematic uncertainties and the other
backgrounds. See [Cowan et al., section 5.1.1](https://arxiv.org/html/1007.1727v3#S5.SS1.SSS1)
for the counting-experiment treatment.

**Hand in:** two signal/background overlays, your cut choices, the final
training and validation rows (MC counts, efficiencies, S, B and S/sqrt(B)),
and a short explanation of whether the improvement is supported by the statistics.

## Towards the four-parameter study

To see how the inclusive signal rate changes with the two cubic couplings,
try the [cross-section fit exercise](coupling_contours.md).
Then use your saved cuts and validation yields to
[plot the score in the coupling plane](significance_plane.md).

The signal rate and efficiency depend on **(m_eta0, theta, lambda_112, lambda_122)**.
`point_result.csv` records these coordinates from the actual signal LHE card,
alongside the cuts, luminosity, yields and input checksums:

| Coordinate | UFO/card input | Current point |
| --- | --- | --- |
| m_eta0 | `MASS 99925` | 400 GeV |
| theta | `ctheta = cos(theta)`, `stheta = sin(theta)` | about 0.20136 radians |
| lambda_112 | `BSM 16`, named `kap112` | 100 GeV |
| lambda_122 | `BSM 17`, named `kap122` | 100 GeV |

Here lambda means the model's dimensionful `kap` input: the cubic vertex
factors are **-2 i lambda**, as explained in the [physics notes](physics.md).
For each new point, generate and shower appropriate signal events with
consistent widths and decay probabilities, then repeat this analysis. Reuse
the background when its process and analysis settings are unchanged. Changing
a cut window or a label does not generate a new parameter point.

This is a four-dimensional space; display a two-dimensional slice by fixing
the other two coordinates. Decide whether to use common cuts across a slice
or to optimize each point, and validate that choice consistently. The
[instructor notes](cut_optimization_setup.md) describe the generation changes
and checks needed before extending beyond this benchmark.

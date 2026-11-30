# Validation and troubleshooting

## What was checked

On 5 October 2026, the tutorial was tested locally on macOS/Apple Silicon with
Python 3.12.14, GNU Fortran 16.2.0, NumPy 2.5.3, Matplotlib 3.11.2 and six 1.17.0.
The full generation test used MadGraph's official 3.5.16 Git tag, commit
`3ea6e242a6021cc909c1016dd1a4f0ab1c398ac7`. The UFO was installed from the original
archive, excluding obsolete caches. A separate check of the manual installation
and plotting lesson is recorded below.

- Model installation and a second, idempotent installation both succeeded.
- MadGraph imported the model and generated `g g > h eta0 [noborn=QCD]` with
  0 Born, 20 loop and 6 R2 diagrams in its generation log.
- The bundled CutTools and IREGI libraries compiled, and MadLoop initialisation
  completed. Optional Ninja and Collier were disabled by the generation card.
- The supplied run card produced 100 undecayed events, using seed `12345` as
  recorded in the run banner. The generated cards were checked against the
  beam, PDF, scale, mass, coupling and weight settings in the tutorial.
- The analyser read that actual gzipped LHE v3 output, including its `<generator>`
  metadata, selected all 100 events and produced all six plots plus CSV/JSON.
- The maximum four-momentum residual was about `8.2e-8 GeV`, consistent with
  rounding of the written momenta. Pair pT and the difference of the two scalar
  transverse momenta were zero at the stored precision.
- The nominal weights summed to the `<init>` cross section, `2.980640e-4 pb`.
  Each uncut histogram integrated to that value, with no flow entries for this
  small sample. The integration uncertainty in `<init>` was `1.347514e-6 pb`.
- With `pT(h) >= 100 GeV`, 59 events passed and the selected cross section was
  `1.7585776e-4 pb`, exactly 59% of the inclusive value for these equal-weight
  events. The histogram area was reduced by the same factor of 0.59.
- The synthetic signed-weight fixture and the actual pilot passed the original
  seven regression tests covering kinematics, gzip, nominal/variation weights,
  init metadata, `sum(w²)`, bin widths/flow, selection normalisation and invalid
  input handling.
- Representative PNG output was visually inspected for labels and layout.

The small real sample is available in `examples/gg_h_eta0_pilot.lhe.gz`. The
fixture under `tests/fixtures/` is synthetic and has no physical cross section.

These checks establish a working generation-to-analysis path for the stated
inputs. They are not a validation of the model against a second calculation,
a gauge-invariance study, a survey of other platforms, or a theory uncertainty
assessment. The cross section above is a recorded smoke-test result, not a
published reference prediction.

## Checks of the manual workflow and plotting lesson

The revised student instructions and simpler plotting interface were checked
on the same machine and date:

- The official `MG5_aMC_v3.5.16.tar.gz` release archive was downloaded, copied
  into a fresh `Work/` directory and extracted. Its top-level directory was
  `MG5_aMC_v3_5_16`, and its `VERSION` reported `3.5.16`, dated `2026-07-03`.
- `loop_sm_scalar_source.tar.gz` was copied into that installation's `models/`
  directory and extracted using the README's commands. All 24 included files
  were compared with the original model archive and were byte-for-byte equal.
- The settings, model import and process-generation commands from the README
  ran in that release, again giving 0 Born, 20 loop and 6 R2 diagrams. This
  separate check stopped at diagram generation; the compiler and complete
  event-generation checks above used the Git distribution.
- All nine regression tests available at that stage passed. The two additional
  checks run the actual plotting command with a selection in both normalisation
  modes, and check the explanatory error for a missing per-event list entry.
- The six revised plots were compared numerically with the original analyser's
  output for the same 100-event sample. Bin edges, densities and statistical
  errors agreed to numerical precision.
- The three pair-rapidity snippets were taken directly from the README and
  inserted into a temporary copy of the student script. Running that copy
  produced seven PDF and seven PNG plots. The new rapidities agreed with
  `0.5 * log(E_gluon_plus / E_gluon_minus)` calculated from the incoming gluons.
  The new histogram integrated to the inclusive cross section; after the
  100 GeV Higgs-pT cut its area was 59% of the inclusive cross section, as expected.
- Representative pT and pair-rapidity PNGs were inspected for labels and layout.

The pair-rapidity solution is deliberately left as a student exercise in the
distributed script. The CSV now labels its weighted bin contents `bin_integral`
and `bin_sumw2`: these use the normalised plotting weights, in pb and pb² for
cross-section plots, or inclusive fractions and their squares for shape plots.

## Python compatibility check

On 12 October 2026, the `zip(..., strict=True)` call was replaced with an
explicit event/weight length check and plain `zip`. All ten regression tests,
including the plotting commands and the new mismatched-length check, passed
with Python 3.9.6 (NumPy 2.0.2, Matplotlib 3.9.4) and Python 3.12.14
(NumPy 2.5.3, Matplotlib 3.11.2). These checks cover the LHE analyser;
the full MadGraph generation test above used Python 3.12.

The subsequent compatibility audit checked the remaining syntax, standard-library
calls, NumPy operations and Matplotlib plotting calls. It found no additional
Python 3.9 language/API incompatibility. It did reproduce a dependency problem:
Matplotlib 3.7.0 with NumPy 2.0.2, a combination allowed by the old requirements,
failed on import with `_ARRAY_API not found` and `numpy.core.multiarray failed
to import`. The requirements now select Matplotlib 3.9.4 or newer, tested with
both NumPy 1.x and 2.x. This is an example of the
[binary compatibility problem described by NumPy](https://numpy.org/doc/stable/user/troubleshooting-importerror.html#downstream-importerror-attributeerror-or-c-api-abi-incompatibility).

The expanded test suite also exercises:

- the real 100-event sample as plain and gzipped LHE, including paths with spaces;
- script and module invocation, help, invalid arguments and readable error messages;
- PDF/PNG output, CSV/JSON contents and normalisation with and without a cut;
- refusal to overwrite existing plots, followed by an explicit `--overwrite` run;
- the exact three README snippets for adding the seventh, pair-rapidity plot.

All thirteen tests passed locally on macOS/Apple Silicon with Python 3.9.6
using both NumPy 1.24.0 and 2.0.2 with Matplotlib 3.9.4, and with Python 3.12.14
using NumPy 2.5.3 and Matplotlib 3.11.2.

The GitHub workflow `.github/workflows/python-compatibility.yml` runs these
checks on pushes and pull requests. It tests Python 3.9 with minimum and latest
compatible dependencies, plus Python 3.12 with latest compatible dependencies.
The minimum combination is NumPy 1.24.0, Matplotlib 3.9.4 and six 1.16.0.

## Four-lepton exercise validation

On 19 October 2026 the stable-Higgs four-lepton continuation was tested with
MadGraph5_aMC@NLO 3.5.16, Python 3.12.14, NumPy 2.5.3 and Matplotlib 3.11.2.
This used the existing local Git distribution of MadGraph and the supplied UFO.
The input cards are in `cards/`; the complete metadata and internal decay run
card are saved with the example under `examples/`.

The width calculation included all open tree-level two-body channels for eta0
and Z, with the Higgs and top widths zero. It gave `Gamma_eta0 = 1.864508 GeV`
and `Gamma_Z = 2.441756 GeV`. Independent tree-level formula checks used the
vertex `eta0 h h: -2 i kap112` and the mixing-scaled Standard Model ZZ vertex:

| Partial width | MadGraph [GeV] | Analytic formula [GeV] |
| --- | --- | --- |
| eta0 to h h | 0.7764997 | 0.7765018 |
| eta0 to Z Z | 0.3082500 | 0.3082480 |

Both agree within `2e-5` relative tolerance. The width workflow copies the
teaching parameter card into the new process first, then uses that same path
for input and output. This avoids MadGraph's numerical width integration using
an older, already-existing output card. The model source was not changed.

A separate production run generated 100 events with seed `23456`, the documented
13 TeV beams, `nn23lo1` PDF, HT/2 scales, and the checked widths. Its cross section
was `(2.956610e-4 +/- 1.454767e-6) pb`. The original zero-width production pilot
was not used as the input to this decay run and is unchanged.

MadSpin used `spinmode none`, input seed `34567`, and the single complete chain
`eta0 > z z, z > e+ e-, z > mu+ mu-`. The internal decay-generation seed was
`750713659`, derived from the input seed. Its internal run card has all kinematic
cuts disabled and `bwcutoff = 15` for the two Z resonances. The full-chain partial
width was `(6.9886e-4 +/- 1.1999e-5) GeV`.

The ratio of that partial width to the approximate eta0 total width is
`3.7482277e-4`. It agrees, up to the precision written to the LHE file, with the
decayed/production cross-section ratio `3.7482275e-4`. The factorised on-shell
estimate `B(eta0 -> ZZ) * 2 * B(Z -> ee) * B(Z -> mumu)` is `3.9098550e-4`.
The roughly 4.1% difference is consistent with finite Z resonance windows and
the decay-integration uncertainty; the factor of two is included. This comparison
is a normalisation diagnostic, not an independent precision decay calculation.

The actual decayed sample passed these checks:

- Exactly 100 events have one status-1 Higgs and the four required status-1
  leptons, with intermediate eta0 and Z records.
- The maximum incoming-minus-outgoing four-momentum residual is about
  `1.15e-6 GeV`. The largest deviation of reconstructed `m_4l` from 400 GeV is
  `2.76e-8 GeV`, consistent with the written event precision.
- The nominal weights sum to the decayed LHE cross section, `1.1082047e-7 pb`.
  Each completed uncut mass histogram integrates to that cross section.
- Requiring every lepton to have `pT >= 10 GeV` selects 95 events: weighted
  efficiency `0.95` and selected cross section `1.052794465e-7 pb`. All three
  cut histogram integrals agree with that value, including flow bins.
- The guide's six Python snippets were applied to a temporary copy of the
  starter. The completed script produced all three PDF/PNG mass plots; the
  distributed starter still produces only `m_ee`. All three completed plots
  were visually checked for peaks, labels and layout.
- All **23 regression tests** passed with Python 3.12.14, including the thirteen
  existing production-analyser tests. The
  additions cover the real decay sample, analytic width checks, reconstruction,
  status filtering, incompatible final states, signed weights, cutflow exports,
  threshold boundaries, mismatched event/weight lists, zero-event selections,
  flow bins, output protection,
  and execution of the exact worksheet snippets in both normalisation modes.

The beginner walkthrough was also checked on 19 October 2026. The four run
commands were read directly from the guide and executed in a temporary tutorial
directory using the supplied 100-event sample. Starting from the distributed
script, the guide's additions were applied in order: the starter produced one
mass plot, the muon-pair step produced two, and the four-lepton step produced
three, each in PNG and PDF. The baseline selected 100 events and the 10 GeV
lepton cut selected 95. The checks verify the commands and code snippets;
they are not a classroom trial with students.

The decayed LHE uncertainty `5.4527976e-10 pb` is the production integration
uncertainty scaled by the branching factor. It does not include the separately
measured decay-integration uncertainty. The plots' bin errors use squared event
weights at fixed normalisation. No detector, shower, background or theory-variation
study was performed. The sample and checks are for the teaching benchmark.

## Reproduce the analysis checks

```bash
python -m pip install -r requirements-jets.txt
python -m unittest discover -s tests -v
python lheanalyzer/lhe_analyzer.py examples/gg_h_eta0_pilot.lhe.gz check
python lheanalyzer/lhe_analyzer.py examples/gg_h_eta0_pilot.lhe.gz check_pt100 --min-pt-h 100
python lheanalyzer/lhe_four_lepton.py examples/gg_h_eta0_2e2mu_pilot.lhe.gz check_4l
python lheanalyzer/lhe_four_lepton.py examples/gg_h_eta0_2e2mu_pilot.lhe.gz check_4l_pt10 --min-lepton-pt 10
```

Inspect `results/check/summary.json` and the CSV, and repeat the generation
commands in the README to test your local generator/compiler combination.
Different platforms or integration histories can change the sampled events;
compare conserved quantities and statistically compatible results, not a
byte-for-byte event-file match.

## Common problems

**Plotting fails with `_ARRAY_API not found` or `numpy.core.multiarray failed
to import`.** An old Matplotlib installation may have been built for NumPy 1.x
and cannot load with NumPy 2. Activate the Python environment used for this
tutorial and install the updated requirements:

```bash
python -m pip install --upgrade -r requirements.txt
python -m pip check
```

Then rerun the analysis. `python -m pip` uses the same interpreter as the
analysis command. The requirements now exclude the incompatible Matplotlib
3.7 release tested above. A successful `pip check` only checks package metadata;
running the example analysis also checks that the plotting libraries can load.

**`TypeError: zip() takes no keyword arguments`.** An earlier version of the
analyser used `zip(events, weights, strict=True)`. The `strict` option was
[added in Python 3.10](https://docs.python.org/3.10/library/functions.html#zip),
so that line fails on Python 3.9 and earlier. The current analyser checks the
list lengths separately and uses `zip(events, weights)`.

From the tutorial repository, run `git pull --ff-only` to obtain the fix. If
you have already edited the analysis for your project, keep those edits and
make this small change yourself: remove `, strict=True` from the `zip` call,
and add the following at the start of `analyze()`, with four spaces of indentation:

```python
    if len(events) != len(weights):
        raise ValueError("Each event must have exactly one weight.")
```

Check the interpreter you are using with `python --version`. The complete
MadGraph setup in the README was tested with Python 3.12; activate the tutorial
environment with `source .venv/bin/activate` before running its commands.

**The model cannot be imported.** Check that the directory is named
`models/loop_sm_scalar` inside the actual 3.5.16 installation being executed.
Use the source-only archive and the manual copy/extraction commands in the
README. The original archive includes caches made by older Python/MadGraph
versions; the source-only copy omits those caches. If a previous installation
of this model is present, ask your instructor to check it before replacing it.

**Compilation takes several minutes.** The first run builds loop libraries.
In this test, the IREGI complex-matrix source took several minutes to compile.
Wait for the compiler to finish, and read its diagnostics if it fails. Check
that `gfortran`, a C/C++ compiler and `make` are available. A successful model
import alone does not test compilation or event generation.

**A source checkout prints a development-version banner.** The Git checkout
used for the initial validation includes `bin/create_release.py`, which triggers
that generic banner in 3.5.16. The README uses the packaged release instead.
If using Git, check the exact commit and `VERSION`.

**The output directory/run name already exists.** Keep prior runs and choose
a different name in the MadGraph `launch` command, or a different analysis label
when running the Python script. A run should be identified by its saved banner
and cards.
MadGraph may reset `iseed` to zero in the working run card after consuming it;
use the saved run banner for the seed actually used.

**MadGraph exits but there is no LHE file.** Inspect the full log for the first
error and look for the final cross-section/event-count summary. MadGraph can
return shell status zero after a command error; file existence and a readable,
complete LHE sample are part of the test.

**No events pass the analyser.** The initial exercise requires exactly one
outgoing `h` and one outgoing `eta0`. Decayed samples, extra partons or a very
hard selection need a different analysis or looser cuts. Do not select an
intermediate resonance as if it were an outgoing particle.

**A plotted integral is too small.** Include bin widths, inspect underflow and
overflow integrals, and account for the selection efficiency. Enlarge the range
of `bins=np.linspace(...)` in the appropriate `make_plots()` call when a changed
mass or collider energy extends the plotted range.
Include negative weights in the sums; calculate their errors using squared weights.

**The reader reports a malformed/truncated file.** Check that the run and
compression finished. Do not analyse a file while it is being written or simply
concatenate independent LHE runs. Multiple-subprocess files and weight strategies
other than those described in the physics notes require an extended reader and
an explicit normalisation prescription.

## Higgs-decay and background exercise

On 26 October 2026 the continuation to `h -> b b~` was generated and checked
with the same MadGraph5_aMC@NLO 3.5.16 Git distribution. The model archives
and both earlier real examples were verified unchanged. The new source,
cards, small examples and metadata are separate from generated process files.

- The signal has 100 events with two status-1 bottom quarks and four status-1
  leptons, with an intermediate Higgs, eta0 and two Z bosons. The background
  has 500 events with the same outgoing particles, including both gluon and
  light-quark initial states.
- The largest incoming-minus-outgoing four-momentum residual is `1.121e-6 GeV`
  for signal and `1.070e-7 GeV` for background. Reconstructed signal masses
  differ from 125 and 400 GeV by at most `5.61e-8` and `4.96e-8 GeV`, respectively.
  The reconstructed bottom-pair pT agrees with the intermediate Higgs pT to
  within `2e-6 GeV`.
- The h-to-bb partial width, `0.00517510 GeV`, agrees with the tree-level
  expression `3 G_F m_h m_b^2 cos(theta)^2 / (4 pi sqrt(2)) * beta_b^3` within
  `2e-5` relative tolerance. The non-decay parameters agree with the previous
  benchmark. The total width also includes the tau pair and the UFO's effective
  photon-pair channel, as documented in the generation notes.
- The signal's final/production cross-section ratio agrees with the product
  of MadSpin's h and eta0 branching factors. The eta0 factor agrees within
  10% with `B(eta0 -> ZZ) * 2 * B(Z -> ee) * B(Z -> mumu)`, including the
  finite-Z-window and integration effects discussed for the previous lesson.
- The guide's selections give `100 -> 96 -> 82 -> 82 -> 82` signal events and
  `500 -> 456 -> 66 -> 7 -> 3` background events. Weighted cutflows and selected
  cross sections agree with these fractions for the supplied positive,
  equal-weight samples. Individual histogram integrals and comparison-plot
  integrals agree with the stated normalisations, including flow bins.
- All six Python additions and all nine marked student commands were executed
  in order in a temporary tutorial directory. The distributed starter made
  three plots, the first addition made four, and the completed exercise made
  five, in PNG and PDF. The comparison program produced shape and rate overlays,
  histogram CSV, selection tables and JSON reports.
- All **31 tests** passed with Python 3.12.14, NumPy 2.5.3 and Matplotlib 3.11.2.
  These include the 23 earlier tests plus eight for the new reconstruction,
  truth-status filtering, light-quark initial states, invalid samples and cuts,
  signed weights, mass-window boundaries, empty selections, sample checksums,
  decay normalisation and executable student workflow. A syntax compilation
  check also passed with Python 3.9.6; the new full suite was run locally with
  Python 3.12, not with Python 3.9.
- The bottom-pair mass, four-lepton mass and pair-pT shape overlays, and a rate
  overlay after mass windows, were visually checked for labels, peaks and layout.
  The signal peak bins are centred on their fixed parent masses. The background
  bottom-pair distribution has four overflow entries after the momentum cuts;
  these contributions are included in normalisation and report exports.

The distributed signal comes from a new production run and a single MadSpin
pass specifying both scalar decays. No existing sample header was edited.
The samples test reconstruction and selection at parton level. No complete
background model, interference calculation, detector resolution, b-tagging
model or discovery sensitivity was evaluated. The Higgs branching approximation
and the background's limited process content are stated in
[the generation guide](higgs_bb_generation.md).

## Herwig and HwSim jet lesson

On 2 November 2026, the following checks completed for [the jet lesson](jets.md):

- Generated three independent 10,000-event signal samples and a 50,000-event
  background with MadGraph 3.5.16. The original pilots and model archives are
  unchanged. `scripts/verify_samples.py` checked all 80,000 outgoing topologies,
  unique final-state momenta, positive equal weights, weight sums, four-momentum
  conservation, appropriate reconstructed scalar masses and SHA-256 checksums.
  The largest LHE four-momentum residual is below `5e-5 GeV`; all target mass
  errors are below `1e-4 GeV`. Actual maxima are in the sample manifest.
- Checked both final/production decay factors against the integrated decay
  partial widths divided by the frozen total widths. The eta0 factors agree
  within 5% with `B(eta0 -> ZZ) * 2 * B(Z -> ee) * B(Z -> mumu)`; the Z windows
  and finite-width phase space account for differences from factorised on-shell
  branching ratios. Both e/mu assignments are included.
- Ran Herwig 7.3.0/ThePEG 2.3.0 with FastJet 3.5.1, ROOT 6.40.04 and HwSim commit
  `51ba33aea55ddbee0df8309d425b6fbdde1ceee3`. Initial 30-event signal and 100-event
  background smoke runs were followed by 1,000-event runs for each larger input,
  and 1,000 signal events with R = 0.6. All completed with the requested ROOT
  entry count, unit nominal weights and 1,000 hard-event attempts. The hard
  cross sections agree with the LHE values to the precision printed by Herwig.
  The maximum Herwig consistency residual in these 1,000-event runs was
  `0.468 MeV`. Shower ROOT products remain local; students generate their own.
- Executed all **12 marked student commands** and both exact HT additions in
  order in a disposable tutorial copy, including new Herwig signal/background
  runs. The starter produced three observables, the completed exercise four;
  every plot was written as PDF and PNG. Shape/rate overlays, CSVs and JSON
  reports were produced. The activation sequence was checked with both Herwig
  and the tutorial Python interpreter available.
- With seeds 22001/22002, R = 0.4, pT >= 25 GeV and |eta| < 2.5, exactly two
  accepted b-jets occurred in **622/1000 signal** and **86/1000 background**
  events. Raising the signal jet threshold to 40 GeV gave **384/1000**.
  The R = 0.6 signal check gave **666/1000** at 25 GeV. These are checks of this
  software/setup/seed combination, not universal efficiencies.
- All **40 Python tests** passed locally with Python 3.12.14, NumPy 2.5.3,
  Matplotlib 3.11.2 and Uproot 5.7.7. Nine new tests cover the separate jet
  collections, pair selection, acceptance cuts, ROOT padding and invalid data,
  signed weights, flow-bin integrals, empty selections, CLI/run-count checks,
  comparison consistency, the HT additions, and sample/LFS metadata. Python
  3.9.6 syntax compilation also passed; its full runtime suite was not run locally.
- Visually inspected the signal mass plot, signal/background mass and both
  multiplicity overlays, and the HT rate overlay for readable labels, binning,
  error bars and the broadened Higgs peak.

The larger hard samples do not add perturbative orders or a complete background
calculation. This validation does not include detector simulation, experimental
b-tagging, pileup, a fresh Herwig installation on another platform or full-sample
showering of all 80,000 hard events.

### Parton and hadron mass comparison

Also on 2 November 2026, the new comparison in exercise 2 was checked using
the 10,000-event fully decayed signal LHE and the completed 1,000-event Herwig
signal run above (seed 22001, R = 0.4):

- Ran both new commands directly from the guide in the disposable tutorial
  copy. They produced shape and rate overlays in PDF/PNG, histogram CSVs,
  selection tables and JSON reports. This reused the existing ROOT file;
  no additional shower run was needed. The original 12 commands were checked
  in the earlier walkthrough; the guide now has 14 marked commands.
- With |eta| < 2.5, the 25 GeV threshold selected **7,663/10,000** LHE bottom
  pairs and **622/1,000** jet pairs. Repeating at 40 GeV gave **5,386/10,000**
  and **384/1,000**, respectively. These selections are applied separately
  to the two samples; these counts are not an event-matched migration study.
- Checked the histogram CSV integrals together with the JSON flow bins.
  The default shapes integrate to one. At 25 GeV the rate integrals are
  `8.1447544188e-8 pb` for the partons and `6.6110514e-8 pb` for the jets,
  matching the selected cross sections within relative tolerance `1e-12`.
  Three accepted jet pairs lie above the plotted 300 GeV upper edge and
  contribute to the overflow and normalisation.
- Visually inspected the shape and rate overlays, including labels, common
  10 GeV bins, error bars, the single-bin parton peak and broader jet peak.
- All **46 Python tests** passed locally. Six added tests cover outgoing
  status filtering, four-vector sums, incompatible final states, acceptance
  boundaries, separate rate normalisations, signed weights and flow bins,
  empty selections, source/run consistency, and the guide's comparison
  commands and overwrite protection. Python 3.9.6 syntax compilation passed
  for the changed analysis and tests; the local runtime suite used Python
  3.12.14 and the package versions recorded above.

## Cut optimization in bb + four leptons

On 9 November 2026 the [cut-optimization lesson](cut_optimization.md) was
checked with the existing large LHE samples and new local Herwig runs:

- Herwig 7.3.0/ThePEG 2.3.0, with the FastJet, ROOT and HwSim versions recorded
  above, completed **8,000 signal events** with seed **33001** and **40,000
  background events** with seed **33002**. There were 8,000 and 40,001 hard-event
  attempts, respectively. The largest reported four-momentum consistency
  residuals were 0.348 and 0.482 MeV. This tested the existing local installation;
  the Timur module commands are the student setup, not a separate installation
  test performed here.
- The final Herwig rates were **1.06287e-7 pb** for signal and
  **0.00043692 pb** for background. Herwig printed the latter as
  `0.43692(2)e-06` nb. This exposed and fixed a rate-parser error that discarded
  the exponent when a parenthesized uncertainty was present. A regression test
  covers that format and malformed tokens; ordinary scientific notation still
  works. The Herwig rates are used directly, including its event rejection.
- Executed all four marked analysis commands from the guide, then its extra
  `"ht": [0, 500]` cut. The baseline, manual selection, validation and HT runs
  each produced ten PDF/PNG plot pairs, histogram and event CSVs, a cutflow,
  parameter-point CSV and JSON summary. The scan produced all 27 joint trials
  and a frozen selection. ROOT files, plots and run reports remain local;
  the source LHE samples, pilots and model archives were not changed.
- With split seed 31415, training contains 4,000 signal and 20,000 background
  records. Exactly four accepted leptons and two accepted truth b-jets select
  **1,720 signal and 1,113 background** training records. Every cutflow yield
  was checked against the inclusive subset denominator and the pb-to-fb
  conversion. All histogram CSV integrals, including JSON flow bins, agree
  with unit area or the selected expected yield to relative tolerance `1e-12`.

For the supplied grid, the best supported training choice was
**70 <= m_bb <= 170 GeV**, **380 <= m_4l <= 420 GeV** and **pT(bb) >= 0 GeV**.
The last bound adds no selection. At 3000 fb^-1 the checked results were:

| Selection and subset | Signal MC | Background MC | S | B | S/sqrt(B) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Object selection, training | 1720 | 1113 | 0.137110 | 72.943794 | 0.016054 |
| Supplied manual cuts, training | 1153 | 19 | 0.091912 | 1.245222 | 0.082366 |
| Best supported scan choice, training | 1403 | 14 | 0.111840 | 0.917532 | 0.116758 |
| Frozen scan choice, validation | 1427 | 16 | 0.113754 | 1.048608 | 0.111086 |
| Manual cuts plus HT <= 500 GeV, training | 1052 | 19 | 0.083860 | 1.245222 | 0.075151 |

The validation sample has a separate 4,000 signal and 20,000 background
records. Each half predicts the full-luminosity yield; the two predictions
are not added. These results are specific to these samples, seeds and cuts.
The grid was fixed before inspecting validation. An earlier scan of the
1,000-event shower samples found no choice with ten background MC events
after selection and correctly wrote no winner.

- All **55 tests** passed locally with Python 3.12.14, NumPy 2.5.3,
  Matplotlib 3.11.2 and Uproot 5.7.7. Eight new optimization tests cover ROOT
  lepton reconstruction and padding, charge/flavour multiplicities, acceptance
  boundaries, joint correlated cuts, luminosity and weight normalization,
  effective MC counts, empty selections, nonzero flow bins, training/validation
  separation, source-card provenance, frozen-cut checks and executable guide
  commands. A ninth added test covers the Herwig rate format above.
- Python 3.9.6 syntax compilation passed for the analysis and tests. Its full
  runtime suite was not run locally.
- Visually inspected the baseline bb and four-lepton mass shapes, the selected
  bb yield overlay and the scan plot. Labels, units, subset names, legends,
  error bars, mass peaks and the distinction between ranked and unsupported
  scan choices were checked.

The current signal gives only **0.318861 events before cuts** at this
luminosity, and the optimized background expectation is about one event.
These S/sqrt(B) values illustrate cut optimization; they are not validated
Gaussian discovery significances. No additional background processes,
detector effects, systematic-uncertainty model, new parameter points or
four-dimensional sensitivity scan were evaluated.

### Projecting the optimized cuts onto the cubic-coupling plane

The [follow-up exercise](significance_plane.md) was run with the saved training
cuts and validation yields above, at 13 TeV, $m_{\eta^0}=400$ GeV,
$\sin\theta=0.2$ and $3000$ fb$^{-1}$. The example gives $B_0=1.048608$ at
every point. The table compares the reference point with a second point at
half the reference value of $\lambda_{112}$.

| $(\lambda_{112},\lambda_{122})$ [GeV] | $\Gamma_\eta$ [GeV] | Production fit [fb] | $\mathrm{BR}_{ZZ}/\mathrm{BR}_{ZZ,0}$ | $S$ | $S/\sqrt{B}$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| $(100,100)$ | 1.864508 | 0.298282 | 1.000000 | 0.113754 | 0.111086 |
| $(50,100)$ | 1.282132 | 0.303983 | 1.454225 | 0.168585 | 0.164631 |

The first row reproduces the final validation cutflow. All 2,091 CSV rows
agreed with the product of the reference yield, the production ratio and
the branching ratio to relative precision $10^{-12}$. The guide command and
the student's extra contour were run in a temporary copy, and both plots were
visually checked. All 58 local tests passed. These projections use the cut
efficiency measured at the simulated reference point.

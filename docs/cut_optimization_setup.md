# Instructor notes: cut optimization and parameter scans

> **Important — repeat this in every new terminal or SSH session:**
> [Load and check the tutorial environment](environment.md) before running commands.
> Use `python` from that environment for the exercises.

The [student lesson](cut_optimization.md) is a working counting analysis of
the existing 13 TeV signal and QCD bbZZ background at particle level.
It uses the same HwSim isolation and truth b tagging as the jet lesson,
then requires one accepted particle of each lepton charge/flavour and exactly
two accepted b-jets. Photons are not added back to the lepton momenta.

## What the calculation does

`jetanalyzer/bb4l_analysis.py` reads populated ROOT slots and reconstructs
m_bb, m_4l, m_ee, m_mumu, pT(bb), pT(4l), HT, jet multiplicity and deltaR(bb).
It uses the existing jet reader, four-vector mass function and Herwig rate
parser. The earlier starter analysers are independent of this continuation.
All analysis cuts are inclusive lower/upper bounds combined by Boolean AND.
Their order affects intermediate cutflow rows, but not the final selection.

Each sample is split before selection by a seeded permutation. The first
floor(N/2) shuffled entries form training; the rest form validation. The
background uses seed + 1. The default seed is 31415. For either subset,

```text
event yield weight = 1000 × L_fb × sigma_Herwig_pb × nominal_weight / inclusive_subset_sumw
N_eff = (selected_sumw)^2 / selected_sumw2
```

Both subsets therefore estimate the full-luminosity yield. Simulation errors
use sqrt(sum(w^2)) after normalization, with the divisor fixed, following the
existing plotting convention. They do not include cross-section integration
errors, uncertainty in the normalization divisor, theory or detector uncertainties.
Only positive nominal weights are accepted in this lesson. The existing jet
and LHE analysers still support their previous weight conventions.

Shape integrals include underflow/overflow; yield integrals reproduce the
selected event expectation. Empty selections produce zero plots and a cutflow.
The events CSV contains only the requested subset, including events that fail
the baseline, so the denominator and correlations can be examined without
opening the validation records during optimization.

The optimizer ranks only trials with positive S and B and at least ten
effective background MC events. This is a modest teaching guard on simulation
statistics, not a criterion for the Gaussian approximation. With unequal
positive weights N_eff can be smaller than the number of records. B = 0 gives
a null score in JSON and an empty CSV field. No pseudocount or arbitrary
background floor is substituted. An unsupported scan writes no winner.

The saved winner contains its cut bounds, ROOT checksums, object definitions
and split seed. Validation rejects mismatched inputs or a changed split.
Optimization on the validation subset is disabled. The student can still
overfit by repeatedly inspecting validation; the lesson explains why that
requires a fresh independent evaluation sample.

The current signal gives about 0.319 inclusive events at 3000 fb^-1. We keep
that rate visible. The exercise is about constructing and checking an analysis;
it does not establish discovery or exclusion sensitivity. The background is
only the supplied QCD bbZZ component. Instrumental backgrounds, other physics
processes, tagging/mistag efficiencies, detector response and systematic
uncertainties must be added for a realistic sensitivity study.

## Extending the generator and analysis together

The coordinates in `point_result.csv` come from the signal's checksum-verified
embedded LHE card. The label lambda_112 denotes `kap112` and lambda_122 denotes
`kap122`, in GeV, with vertex convention -2 i kap. Theta is reconstructed with
atan2(stheta, ctheta), after checking their squared sum. Widths and the exact
source/run metadata are saved in `summary.json`.

A future grid should have one parameter/run record and independent validation
events per signal point. Keep the production, decay and shower seeds, generated
cards and checksums with that record. Before producing the grid:

- Update both mixing inputs from theta. Keep the required vertices available
  when importing the UFO; importing with zero couplings can remove them from
  the generated code.
- Recalculate widths and decay probabilities using a stated common prescription
  at each point. The present tree-level two-body approximations and Higgs decay
  branching fraction are described in the generation notes; they are not
  precision Standard Model branching ratios. The eta0 -> ZZ cascade here
  assumes that on-shell Z pairs are kinematically available.
- Update the eta0 mass and width registered in `herwig/LHE-HwSim.in`, which
  currently contains **400 GeV and 1.864508 GeV**. The current preparation helper
  is for this benchmark. For a grid, derive that registration from each signal
  card and track the common shower/object settings separately from the scalar
  inputs. The current analysis deliberately checks common-card agreement
  between signal and background.
- Generate appropriate signal kinematics at each mass and coupling point, or
  validate a matrix-element reweighting method with adequate phase-space
  coverage. Box/triangle interference prevents a generic lambda-squared rate
  rescaling. Branching fractions and selection efficiencies can change too.
- Keep the same luminosity, object definitions and background treatment across
  the comparison. A fixed selection and a selection optimized separately for
  each hypothesis answer different questions; record which is being used.

The fixed on-shell scalar masses and absence of detector smearing can make
very narrow mass windows misleading. Use a realistic mass model/resolution
before optimizing such windows. At larger scalar masses, two Higgs b hadrons
can merge into one jet, so the resolved two-b-jet efficiency must be measured
again; a boosted-Higgs category is a later extension.

For each parameter point, combine the appropriate selected background yields,
then use a likelihood with finite-MC and systematic uncertainties for inference.
The simple S/sqrt(B) columns are useful for debugging and preliminary comparison.
They are not limits, observed significances or a correction for scanning many
signal hypotheses. See [Cowan et al.](https://arxiv.org/abs/1007.1727) for the
likelihood framework. The [validation record](validation.md) lists only checks
actually completed for this implementation.

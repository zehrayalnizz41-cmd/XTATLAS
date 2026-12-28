# XTATLAS — Stata release candidate 0.7.4

**Authors (in order): Dr. Zehra Yalnız, Prof. Dr. Figen Büyükakın, Sinan Bedir.**

Structural adaptive choice estimation for repeated two-player binary games.
The estimator combines a payoff-sensitive logistic choice criterion, adaptive
belief updating, and a user-defined continuation utility difference.

**Release status:** The original balanced-dyad v0.6.0 Monte Carlo and BOS-specific
v0.7.0 estimation do-files ran successfully in StataNow 19.5. The generic
v0.7.4 installable wrapper is a release candidate; the updated reporting and fresh installation still require Stata validation;
no claim of SSC acceptance or general finite-sample validity is made.
Do not submit to SSC until tests/run_checks.do passes on a clean installation.

## Quick start (Stata)

Extract the ZIP to a folder, then cd to that folder. The root contains
xtatlas.ado, xtatlas.sthlp, xtatlas.pkg and stata.toc.

```stata
net install xtatlas, from("FULL_PATH_TO_EXTRACTED_FOLDER") replace
help xtatlas
do "examples/xtatlas_synthetic.do"
```

The generic estimation command does not clear data, set the random seed,
or write files. The standalone examples and replication scripts clear the
active dataset and may write output; save your work first.
See the help file for syntax and stored results.

## Monte Carlo (mandatory replication example)

```stata
do "examples/xtatlas_mc_500.do"
```

This runs the original, independently verified v0.6.0 simulation with
500 replications for each of two correctly specified designs (1,000 total),
100 dyads and 40 rounds per replication. The 100-rep pilot uses the first 100
seeds per scenario and is not independent of the main run.

The results directory includes the full synthetic per-replication .dta
files and aggregate CSVs. All 1,000 original fits, inference and diagnostic
calculations succeeded; joint Wald test power was 100% at the specified
alternative; null joint rejection was 6.0%. The combined moment test was
over-sized (8.8% and 8.4% under the two correctly specified designs).
These results do not automatically validate a rematching design or
the new generic wrapper.

## Real-data example (mandatory reproduction)

Source: Blonski, Ockenfels and Spagnolo (2011), American Economic Journal:
Microeconomics. Article: https://doi.org/10.1257/mic.3.3.164.
Original experiment archive: https://doi.org/10.3886/E114383V1.

Get the original data according to data/README.md. The public-ready ZIP
does not redistribute participant-level data pending verification of the
specific repository license. The locally prepared test bundle supplied
separately includes the reconstructed panel for private research checks.

From the repository root:

```bash
python -m pip install -r requirements.txt
python replication/XTATLAS_BOS_BUILD.py data/BOSdata.dat data/114383-V1.zip data/XTATLAS_BOS_PANEL.dta
```

In Stata:

```stata
do "examples/xtatlas_bos.do" "data/XTATLAS_BOS_PANEL.dta"
```

The new wrapper's real-data example asserts agreement with the original
empirical solution (within numerical tolerance). For the exact previously
executed Stata v0.7.0 reproduction without the new wrapper:

```stata
do "replication/XTATLAS_v0_7_0_EMPIRICAL.do" "data/XTATLAS_BOS_PANEL.dta" all
```

The original empirical analysis used 14,620 decisions, 200 participants,
1,700 dyad-game episodes and 10 sessions. In-sample AUC was 0.7079; McFadden
pseudo-R2 was 0.09379. The approximate sensitivity equality p-value was 0.01363
and learning equality p-value 0.37470; joint F(2,9) p=0.02571. Accuracy at a
0.5 cutoff equaled the majority-class rule. Only two sessions crossed the
two incentive classes. This is not a causal macroeconomic regime comparison.
The opportunity proxy and one-stage Nash reference do not constitute a full
dynamic Nash equilibrium. See docs/MODEL.md.

## Full empirical report (v0.7.4)

```stata
do "examples/XTATLAS_BOS_FULL_REPORT_v0_7_4.do" "data/XTATLAS_BOS_PANEL.dta"
```

The standalone report clears data and writes a timestamped log. The installed
command displays a Stata-native coefficient table directly below the model summary,
with cluster-robust SEs, t statistics (G-1 degrees of freedom), p-values and confidence
intervals. The report also includes natural parameters, regime contrasts and a
publication-ready table. Added descriptive metrics include effective parameter count,
CLAIC, CLBIC, adjusted SSE R2, MSE and Brier skill. CLBIC uses log(G); compare only
identical samples and criteria. All prediction measures are in-sample. With ten BOS
sessions, inference is approximate. Legacy CSV and Monte Carlo results are retained
as historical validation, not newly generated v0.7.4 results.

## Acceptance test

```stata
do "tests/run_checks.do"
```

Run from the extracted root after the prepared panel is in data/.
The script installs the package locally, checks the simulation and real-data
results, repeatability, invalid sample rejection and generated-variable
protection. It does not rerun all 1,000 Monte Carlo fits; run the separate
500-per-scenario example if desired. The installation test writes to the
user's Stata package location. Running the example code alone is not proof
of Stata 16 compatibility; test that version before advertising it.

## License, authors and status

Code license: MIT, as specified in LICENSE; confirm author approval before public release.
Data/source citation is separate from the code license. The author list
is subject to final author approval before public release. For SSC submission, supply authors' affiliations and a designated
corresponding author contact, verify command-name availability, and retain
the logs of all validation steps. See docs/RELEASE_CHECKLIST.md.

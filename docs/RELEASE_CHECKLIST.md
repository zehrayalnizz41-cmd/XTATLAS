# SSC / GitHub release checks

## Completed
- Ado command name matches filename and manifest; Stata-native help file, package
  manifest and site index included.
- Generic Mata routines namespaced; no clear all, seed changes, or file saves in
  estimator; selected episodes, paired actions, binary support and clusters checked.
- Reproducible synthetic, actual BOS and 500-per-scenario Monte Carlo entry points.
- Original successful runs preserved without changing the underlying code.
- Full synthetic Monte Carlo result files verified (1,000 main/200 nested pilot).
- BOS reconstructed dataset has 14,620 observations, 200 players, 10 sessions.
- Public-ready package excludes third-party individual-level data.
- Authors ordered Dr. Zehra Yalnız, Prof. Dr. Figen Büyükakın, Sinan Bedir.

## Required before submission
- Run tests/run_checks.do in the extracted local bundle, capture full Stata log.
- Confirm which xtatlas points to installed candidate, not an older local ado.
- Confirm help renders correctly and execute both synthetic and BOS examples.
- Reinstall/uninstall from a clean Stata setup; test Stata 16 or change declared
  minimum version to verified version. Test Windows and ideally macOS/Linux.
- Exercise missing-value, invalid coding, reused pair labels, few-cluster,
  singular-information, repeated-call and if/in error paths; inspect e() contents.
- Test classification support across regimes and dependence assumptions.
- Expand simulation to match the new rematched-panel estimator, calibrate
  small-cluster inference and investigate over-sized combined moment test.
- Confirm author affiliations, corresponding author email, approvals,
  code license and whether xtatlas is already used on SSC/Stata Journal.
- Before redistributing original or processed BOS records, verify the specific
  dataset LICENSE.txt; otherwise retain the download/build instructions.
- Submit only the tested core and help plus documented examples according
  to SSC instructions; do not claim formal SSC acceptance.

## v0.7.4 additional checks (pending)
- Run full BOS report and confirm native coefficient table and publication table.
- Verify composite information criteria and new e() scalars against independent calculations.
- Preserve legacy results separately; do not label them newly validated v0.7.4 results.

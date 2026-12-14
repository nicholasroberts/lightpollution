# MINI/slabhouse reconstruction accepted; Supp Figure 6 — 2026-12-14

Investigator reviewed north-up DoLP/AoP, accepts both reconstructions and
acknowledges cloud movement in slabhouse without requiring further repair.
Both recorded analyzer signs are +1. Original numerical registration warnings
are retained (MINI11; slabhouse4–9,11–12).

Proceed with the same central field/physical/DoLP screening as previous fits.
No additional manual cloud/tree mask is applied in this run; this explicitly
supersedes the earlier pending-mask requirement. Do not claim cloud/tree
artifacts have been removed. Compare held-out agreement and retain the
observational limitation in interpretation.

```bash
git pull --ff-only origin paper-1-polarization-model
python src/run_paper1_supp06.py
```

Reuse accepted north I/Q/U without re-registration, reconstruction or additional
spatial resampling. Start separation70deg; jointly fit solar fraction and shared
solar/lunar separation per site with the unchanged Figure 1 fitter. pmax1,
existing horizon treatment; no ALAN/dilution/extra atmospheric depolarization.

Outputs data/processed/paper1_natural_fit_supp06_01 and
figures/paper1/supplemental/supp_fig06/v01. Standard four-row comparison,
linear viridis/romaO, per-site identical mixture for DoLP/AoP. Summary includes
solar/lunar elevations and held-out errors. Reports/diagnostics, hashes and
explicit visual-acceptance/no-manual-mask provenance are archived.
Fresh output directories required.

Script compilation verified; real image fitting to run on EcoVis.

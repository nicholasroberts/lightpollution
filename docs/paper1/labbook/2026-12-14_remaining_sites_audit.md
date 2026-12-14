# Remaining-site batch audit — 2026-12-14

Investigator requests reuse of existing registration products and one audit of
all remaining locations: minifactory, Ounsdale, Waitrose, slabhouse,
southhorrington, EastHorrington, Gavarnie, Skillinge and Wells Cathedral.

```bash
git pull --ff-only origin paper-1-polarization-model
python src/audit_paper1_remaining_sites.py
xdg-open data/processed/paper1_remaining_audit_01/review.html
python -m zipfile -c data/processed/paper1_remaining_audit_01.zip \
  data/processed/paper1_remaining_audit_01
```

Fresh output is required; use --output with a new version if necessary.
No RAW conversion, registration refit, U correction, sky fit or original-file
mutation occurs in this audit. The checksum-verified saved I/Q/U arrays are
the intended inputs for subsequent processing.

Outputs:
- remaining_sites_audit.json: all saved source candidates, checksum status,
  exposure failures, radiometry, nominal analyzer evidence, Moon/ephemeris and
  recorded visual/celestial statuses.
- remaining_sites_summary.csv: one row per site including NEFs yes/no, count,
  saved/reusable candidate counts and next action.
- review.html and individual reference PNGs: saved Moon candidates and links
  to existing full registration overlays.
- review_images.json: image filenames for reviewing/uploading the batch.

Search all saved locks, including previous retry runs. Never pick a later file
merely because of its path or timestamp. Distinct valid Stokes or celestial
versions are reported for source selection. Numerical success is not new
investigator visual acceptance. A non-null Moon candidate is not confirmed
identity. Missing Moon positions require image selection or independent stars.

NEF counts match canonical site folders case-insensitively anywhere under
data/raw/skyimages and report original filenames; they do not infer analyzer
mapping or equate TIFFs with original NEFs. Alternative folder aliases may need
reconciliation if an expected site has no match. Wells is the separate
cathedral measurement and remains in the audit even if no saved lock exists.

After review, process available sites with the existing Figure 1 method:
independent solar fraction and shared solar/lunar separation per site,
start70deg, pmax=1, no ALAN or extra atmospheric depolarization. Preserve
site-specific analyzer signs and independent celestial orientation.

The final cross-site summary will plot effective camera-green fitted solar
percentage against solar and lunar elevation, retaining held-out fit performance
and boundary outcomes. No universal elevation curve is assumed in advance.

Validation: four synthetic tests verify unmodified Stokes reuse, tamper
rejection, explicit version conflicts, and missing-site classification.
Actual EcoVis inventory and review are pending execution.

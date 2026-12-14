# Visual acceptance of MINI/slabhouse and Stokes rebuild — 2026-12-14

Investigator accepts both alignments for the low-spatial-frequency polarization
analysis. Moving cloud and the large tree are outside the registration target.
No further registration refinement is requested.

Record this as visual acceptance WITH numerical warnings, not numerical PASS.
Keep all source per-exposure quality flags and residuals. Preserve transforms,
reference geometry, Moon picks and independently inferred stellar parity.
No threshold is changed. Use all available complete analyzer quartets recorded
in each source lock; do not invent a missing exposure or incomplete quartet.

```bash
git pull --ff-only origin paper-1-polarization-model
python src/rebuild_paper1_mini_slab_accepted.py
```

Source: data/processed/paper1_mini_slab_repair_01.
Fresh output: data/processed/paper1_mini_slab_accepted_01.
Verify source repair checksums, original TIFF hashes and picked celestial
references. Rebuild I/Q/U with one-pass resampling of original linear-green
TIFFs using existing transforms. Derive nominal analyzer sign from saved
landmark rotations without requiring every numerical registration gate to pass;
apply sign once. This explicitly separates nominal sequence evidence from the
investigator's visual registration acceptance.

Write per-site derived locks, signed camera Stokes, north-up I/Q/U, measured
DoLP/AoP TIFFs and review PNGs, plus accepted_rebuild_summary.json.
The north transform uses selected observed Moon coordinates and reversed parity
supported by previously identified stars. It changes no celestial source time.

Cloud/tree clear-sky masks have NOT yet been selected. The next review should
identify affected regions in north-up maps before fitting, using the existing
fitter's --sky-mask input. Do not claim these regions are automatically masked
or infer a mask from theoretical agreement. No model fit is run at this stage.
This sequencing makes the accepted reconstruction inspectable first.

Validation: script compiles; original numerical flags are kept in a separate
warning list. Real image reconstruction runs on EcoVis.

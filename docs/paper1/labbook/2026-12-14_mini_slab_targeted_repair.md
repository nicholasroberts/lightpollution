# Targeted MINI/slabhouse registration repair — 2026-12-14

Run:
```bash
git pull --ff-only origin paper-1-polarization-model
python src/repair_paper1_mini_slab.py
```

Fresh output: data/processed/paper1_mini_slab_repair_01.
Inspect repair_summary.json and SITE/registration_edges.png.
Original source locks/RAW TIFFs remain untouched.

Checks uploaded point-file source-lock hashes and original linear-green TIFF
hashes. Reuses each site's source lock specified by the uploaded picks:
MINI green_all_sites_01; slabhouse green_retry_02.
Only failed exposures are refitted using existing constrained per-exposure
fisheye registration and saved static landmark correspondences. Passing
transforms are copied exactly. Source-to-reference maps are retained; no
reflection or sky-polarization fit.

The original held-out landmark partition is passed explicitly to the existing
fitter. This prevents validation correspondences from becoming training data.
Default fitter acceptance remains3px inlier cutoff,2px median limit; no
threshold relaxation. Shared reference centre/radius stay fixed. If a failed
exposure has no usable saved correspondences, report pending rather than
invent matches or relax acceptance.

New root locked_site_references.json records source hashes and per-exposure
before/after quality. Full I/Q/U is rebuilt by one-pass resampling original
linear-green frames only when all exposures pass. Signed analyzer correction
is not yet applied; require sequence check before subsequent sky AoP fitting.
User-picked Moon pixels are retained; north-up fitting remains a later stage.
Visual overlay review remains separate from numerical pass.

Validation: Python compilation; synthetic identity correspondence fit with a
nondefault held-out partition retains exact held-out count and recovers
identity; invalid holdout-mask shape rejected. Existing default partition
behavior is unchanged when the optional argument is absent.

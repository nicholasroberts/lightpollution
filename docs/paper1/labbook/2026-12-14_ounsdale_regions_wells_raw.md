# Ounsdale stationary regions and Wells RAW preparation — 14 December 2026

Investigator supplied four stationary Ounsdale polygons in original linear reference coordinates. Retain their reference hash and source lock provenance. Fresh per-exposure fisheye registration uses only matches inside these regions, with existing held-out thresholds. Region selection affects registration only, not the scientific sky mask. Sparse regions may produce insufficient matches; preserve that outcome for review.

Wells inventory contains twelve D850 NEFs, all 14.9 s, ISO 3200, f/3.5, with explicit EXIF +01:00. First reference local 2019-05-21 00:31:23 corresponds to 2019-05-20T23:31:23 UTC. Map chronological surviving filenames to the established campaign acquisition sequence; filename gaps do not change the sequence. This mapping follows the investigator's earlier acquisition-order instruction and is not inferred from EXIF analyzer metadata.

Wells has no established reference geometry here. Extract linear camera-green first, then establish its own rim, centre and celestial anchor before reconstruction or theoretical fitting.

Run from repository root, using fresh output directories:

```sh
python src/lock_spider_site_registration.py \
  --batch data/processed/spider_prc_all_sites_01 \
  --model-run data/processed/spider_heading_all_sites_01/all_sites \
  --sites Ounsdale \
  --linear-raw-manifest data/processed/spider_linear_green_all_sites_01/Ounsdale/linear_raw_manifest.json \
  --registration-model fisheye \
  --landmark-regions config/paper1/Ounsdale_static_landmark_regions.json \
  --output data/processed/paper1_ounsdale_static_regions_01

python src/prepare_spider_linear_raw.py \
  --raw-dir data/raw/skyimages/wells \
  --mapping config/paper1/wells_raw_mapping.json \
  --channel green \
  --output data/processed/paper1_wells_linear_green_01
```

Review Ounsdale/registration_edges.png and registration_summary.json. Wells conversion is preparation only; no other site's geometry, coordinates or date is substituted.

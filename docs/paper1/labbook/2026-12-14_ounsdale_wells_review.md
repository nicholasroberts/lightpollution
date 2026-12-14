# Ounsdale and Wells Cathedral next batch — 2026-12-14

Investigator authorizes progressing both locations. Reuse Ounsdale's existing
green reference geometry and original TIFFs. The retry fails across exposures,
so select narrow stationary skyline/building regions, distributed around the
rim, avoiding stars, Moon, cloud and moving foliage. Static-region picks
constrain image registration only; do not fit the polarization pattern.

Wells Cathedral has12 NEFs according to the preceding audit and no saved lock.
Do not borrow another site's centre/radius, identity, timestamp or RAW mapping.
Inventory actual NEF metadata and show first chronological embedded preview,
then establish its own reference geometry and analyzer mapping.

```bash
git pull --ff-only origin paper-1-polarization-model
python src/prepare_paper1_ounsdale_wells_review.py
xdg-open data/processed/paper1_ounsdale_wells_review_01/Ounsdale_static_picker/pick_static_regions.html
```

Outputs Wells_raw_inventory.json/CSV, Wells_reference_preview.png and
display-only preview provenance, plus Ounsdale's existing polygon picker.
Download Ounsdale_static_landmark_regions.json after selecting regions.
No RAW conversion, registration fit or sky model is run by this preparation.
The Wells embedded preview is display-only, never a polarimetric input.
If retry source lacks an original reference, write an explicit pending note.
Actual file operations run on EcoVis.

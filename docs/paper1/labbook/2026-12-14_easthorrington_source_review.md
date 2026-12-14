# East Horrington legacy source reconciliation

Earlier remaining-site audit found checksum-valid legacy registered Stokes, but no recorded analyzer_groups or astronomical anchor and no NEFs under the canonical site folder. Do not conflate these with verified black-subtracted linear green RAW products.

Run python src/inspect_paper1_legacy_site.py. It reads all saved EastHorrington locks, preserves their transform/quality records, checks available source TIFF/lock/Stokes hashes, reads TIFF EXIF/XMP-derived capture and original camera filename clues, and searches all raw/skyimages subfolders for matching camera stems or site folders. It generates original-reference display previews with normalized log stretch. No original files, arrays, transformations, sign conventions or analyzer mappings are changed. Filename matches are candidates only and require subsequent date/order reconciliation.

Default output data/processed/paper1_easthorrington_source_review_01. Return EastHorrington_legacy_source_review.json and EastHorrington_reference_*.png. Reuse saved registration where provenance supports it; do not refit before source reconciliation.

Validation: helper syntax compiled; full inventory requires EcoVis directories and has not run here.

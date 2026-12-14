# Supplementary Figure 7 — Ounsdale

Generate with `python src/plot_paper1_supp07.py`. Default archive: figures/paper1/supplemental/supp_fig07/v01. Reuses data/processed/paper1_ounsdale_natural_fit_01 without registration, north rotation or fit repetition.

Two rows (DoLP, AoP), four columns (measured, lunar only, solar only, best combined); same renderer, normalization, white 60-degree full-field circle and analyzer-basis display alignment as preceding supplementary figures. Exports PNG/PDF/SVG, full fitted arrays/report, source lock, stellar orientation, north preview, summary CSV/JSON and archive checksums.

Uploaded fit: Sun -21.059925 deg; Moon 10.619754 deg; solar fraction 0 (boundary), lunar fraction 1; shared separation 31.996908 deg, initialized at 70 deg. Withheld AoP-change RMS: lunar/combined 2.091679 deg; solar 2.659128 deg. Combined withheld median absolute error 0.865910 deg (1709 correlated pairs). All 21 block-omission fractions remain zero conditional on fitted separation. Zero is the best-fit boundary under this model, not proof of absent solar light. Original numerical registration warnings for exposures 7 and 10 remain recorded.

Validation: plotting wrapper syntax compiled; actual export requires fit arrays on EcoVis. Renderer checks source checksums, reproduces saved components and verifies Stokes mixture before plotting. No refitting is performed.

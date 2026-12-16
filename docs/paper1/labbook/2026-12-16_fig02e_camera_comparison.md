# Figure 2E matched camera-band comparison — 16 December 2026

Run `python src/plot_paper1_fig02e_camera.py` after pulling the paper-1-polarization-model branch. Saves fresh numerical output data/processed/paper1_fig02e_camera_01 and artwork figures/paper1/fig02e/v04. Candidate pending production review.

Uses original spatial-fit 2B/C HPS/LED amounts and measured/model camera-green Stokes on the unchanged common field, with identical receptor absorbances (0.4/0.04). No spectral conversion and no PRC refit. Sums Stokes before calculating PRC. Each curve is relative to its own peak; this compares amplitude, not absolute heading. HPS/LED curves overlap because the original fitted amounts yield equivalent camera-added intensity. Dashed LED and solid HPS allow the overlap to be seen.

This is camera-band PRC with spider receptor properties, not a measured spider-spectral signal. Remaining discrepancy can reflect intensity weighting and AoP cancellation, which pixel DoLP fitting does not optimize. Previous spectral predictions and v03 correction remain exploratory alternatives, not silently overwritten.

Validation: synthetic equal-Stokes comparison, cancellation of common I/Q/U scaling, and equivalent-lamp curves passed. Full source lineage validation reused from the Figure 2E loader. Site numerical arrays remain on EcoVis, so production values must be generated there.

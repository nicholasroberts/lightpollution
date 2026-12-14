# Wells registration review and natural reconstruction

Uploaded registration_summary(5).json reports all 12 exposures numerically passing. Eleven moving exposures have held-out median errors 0.081361–1.057023 px, 96.6418–99.8847 percent within 3px, and 536–872 held-out matches per exposure. Assistant reviewed the uploaded red/cyan mosaic: cathedral and skyline consistently aligned across the four analyzer groups. This is an assistant review, not an invented investigator acceptance statement. Original numerical quality retained.

Run python src/run_paper1_wells_natural_fit.py to validate registration checksums and all twelve passing transforms, rebuild I/Q/U with one warp from each original TIFF, infer analyzer sign from landmark roll and apply it once, then rotate north using independently derived stellar reversed parity. No registration refitting. Natural fit starts at 70deg and fits common solar/lunar separation plus mixture; pmax=1, no ALAN or fitted atmospheric depolarization.

Wells is absent from the original verified 18-site reference CSV. Runner writes a separate per-run observer CSV using the approximate cathedral coordinates already recorded in the stellar anchor, passes it explicitly to the fitter, and leaves the original verified table unchanged. Approximate observer and provisional rim geometry caveats retained. Registration summary Sun elevation approximately -18.28516deg; Moon 9.70464deg.

Outputs data/processed/paper1_wells_natural_fit_01/north/DoLP_AoP_north.png, fit/solar_lunar_fit.json and site_fit_summary.json. Review these before supplemental archiving.

Validation here: uploaded quality summary read; runner syntax compiled. Full reconstruction and fitting need EcoVis source TIFFs and are not executed here.

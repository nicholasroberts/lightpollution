# Ounsdale seven-star orientation

Uploaded picks match p1 Capella, P2 Vega, P3 Arcturus, P4 Procyon, P5 Alioth, P6 Mizar, P7 Alcaid. At existing UTC 2019-04-20T22:10:39, verified coordinates 52.536202, -2.194967, geometric PyEphem pressure=0, fixed centre and equisolid radius, the reversed-parity solution gives 2.30097 deg RMS and azimuth offset 143.60449 deg. Best opposite-parity catalogue assignment gives 6.04050 deg RMS. Seven-star residuals: 2.77205, 2.64020, 2.75547, 3.40162, 0.99422, 0.95348, 1.15974 deg. All stars used; these are in-sample diagnostics, not a holdout or confidence interval. No sky polarization used. Existing timestamp assumption retained.

Predicted (not observed) Moon: elevation 10.61975 deg, azimuth 131.08760 deg, original pixel approximately (1579.7393, 787.3463). It lies in the tree region of the uploaded image. No Moon centroid is claimed.

Runner verifies picked lock/reference hashes and fixed geometry, preserves numerical warnings and all twelve visually accepted transforms, rebuilds linear I/Q/U from original TIFFs with one registration warp, derives nominal analyzer sign from roll and applies it once, then performs explicit reversed-parity north transformation. It fits solar/lunar fraction and shared neutral separation starting at 70 deg using the existing fitter, without ALAN or additional atmospheric depolarization.

Validation here: computed catalogue matching with PyEphem; runner syntax compiled. Full TIFF reconstruction and fit require EcoVis data and have not been executed here.

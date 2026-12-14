# Four remaining-site celestial picks — 2026-12-14

Investigator supplied JSON picks and marked previews for Waitrose,
southhorrington, minifactory and slabhouse. Preserve original point labels
(including lowercase p3/p4/p5 at Waitrose), coordinates and source hashes.

Candidate identities under the existing saved capture UTC and site coordinates:

| Site | Point identities in label order | Stellar RMS |
|---|---|---:|
| Waitrose | P1 Capella; P2 Arcturus; p3 Alioth; p4 Mizar; p5 Alcaid | 1.3120° |
| southhorrington | P1 Arcturus; P2 Vega; P3 Alcaid; P4 Mizar; P5 Alioth; P6 Spica | 1.3035° |
| minifactory | P1 Arcturus; P2 Vega; P3 Alioth; P4 Mizar; P5 Alcaid | 1.5431° |
| slabhouse | P1 Arcturus; P2 Vega; P3 Deneb; P4 Alioth; P5 Mizar/Alcor; P6 Alcaid | 1.13–1.14° |

All favor reversed bearing parity with fixed saved equisolid centre/radius.
Mizar/Alcor ambiguity at slabhouse P5 has negligible impact on orientation;
do not represent its precise identity as independently resolved.

Selected Moon coordinates:
- minifactory [1462.6666666666667,608.125]. Image elevation29.9738°;
  geometric ephemeris30.3010°, residual−0.3272°.
- slabhouse [1572,601.4583333333334]. Image elevation13.6253°;
  geometric ephemeris11.1363°, residual+2.4890°.

Waitrose star solution predicts Moon near [1609.17,899.41] at the rim;
existing Moon elevation~0.40°. This is a predicted location, not detection.
South Horrington stars predict Moon near [392.54,634.44], near the bright
left horizon and previous candidate. A stellar prediction is not automatic
confirmation of the bright source's identity.

Calculation: PyEphem named stars above geometric horizon, pressure0,height0,
saved source UTCs and verified CSV coordinates. Trial bearings from point/star
pairs within6° elevation; test both parities, nearest distinct-star assignments,
refine one circular-mean bearing offset and recompute spherical position errors.
Fixed centre/radius, no tilt fit or polarization objective. This is a candidate
catalogue search, not a guaranteed exhaustive assignment/uncertainty estimate.
No independent holdout stars. A ~1° positional RMS is not a 1° confidence interval.

Detailed candidates and alternatives:
config/paper1/remaining_celestial_candidates_20261214.json.
Original uploaded picks: config/paper1/remaining_picks_20261214/.

Do not discard/re-register passing exposure transforms. Waitrose and South
Horrington have reusable green Stokes; their derived celestial orientation is
the next processing step. MINI exposure11 and slabhouse registration failures
remain outstanding. Slabhouse Moon elevation residual should be carried in
provenance rather than silently altered. No sky fits have yet been run for these
four sites in this step.

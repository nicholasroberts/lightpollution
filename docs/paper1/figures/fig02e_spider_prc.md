# Figure 2E — PRC at the DoLP-fitted lamp amounts

Confirmed again by investigator on 16 December 2026: this forward calculation using the2B/C spatial-fit amounts is the selected main Figure2E method. The separatePRC-only refit v02 is exploratory and does not replace it.

16December2026. Continues2A–D: no new PRC fitting. Uses Cottage/museum saved Jones Figure2B/C runs under data/processed/paper1_fig02_jones_01. Model natural mixture and shared separation locked; pmax1; no extra atmospheric depolarization. HPS andLED physical band amounts retained exactly from2B/C.

Run `python src/plot_paper1_fig02e.py`. Default numerical output data/processed/paper1_fig02e_prc_01; figure archive figures/paper1/fig02e/v01 (PNG/PDF/SVG, per-site heading curves, full report and numerical summary). Fresh directories required.

Reconstruct response-weighted natural I/Q/U from separately saved lunar/solar component arrays and band-energy weights. Integrate each unit-energy spectrum against wavelength times photon sensitivity exactly once over400–700nm. Use existing510nm alpha-band proxy, UV amplitude0, absorbances parallel0.4 and perpendicular0.04. Add unchanged lamp amount times receptor spectral overlap to I only. Equal included binned pixels, exact common central60degree mask from2B/C. Sum I/Q/U before log receptor contrast. Maximum |PRC|=2atanh(a*hypot(sumQ,sumU)/(b*sumI)), same established absorbance response.

Plot measured camera-green-derived PRC as an experimental spider proxy, unpolluted natural spider prediction and HPS/LED spider predictions, each relative to its own peak over0–180deg. No compass-heading agreement or absolute analyzer calibration claimed. Measuredgreen proxy is not a spectrally reconstructed animal response. Full camera-response calculations also retained in numerical report for consistency with2B/C.

Validation checks source lamp arrays and Figure1 report/arrays/lock hashes; fixed mixture/separation, source components, band weights, physical60degree support and camera predictions reproduced from spectra. Synthetic end-to-end test passed source lineage/unchanged amounts/common support, camera-equivalent HPS/LED scenarios giving distinct pigment-response PRCs, and invariance of maximum PRC to constant Q/U basis rotation. PNG/PDF/SVG archive generated and layout inspected with synthetic fixtures only. Actual site arrays require running onEcoVis; synthetic fixtures are not production results and no numerical site results are asserted here.

Report retains maximum and continuous-heading-median absolutePRC, integratedDoLP, camera/spider spectral overlaps, fixed amounts, source hashes and model assumptions. Source Figure2 fits unchanged; no electrical-energy or measured-radiance claims. Jones zenithshape used uniformly; solar template remains the existing proxy.

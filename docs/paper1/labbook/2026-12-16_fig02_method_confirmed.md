# Figure2 method confirmed — 16 December 2026

## Confirmed Figure 2 method — 16 December 2026

Investigator confirmed: **Fit the spatial patterns once in 2B/C → calculate their PRC in 2E using those same light amounts.** This is the current instruction and supersedes the PRC-objective revision below.

Use 2B/C v04 Jones spatial camera-green DoLP fits, 2D v01 sensitivity panel, and 2E v01 prediction from `plot_paper1_fig02e.py`. Keep source natural geometry, solar/lunar mixture, shared separation, spectra and physical added-band-energy amounts fixed. Apply the spider sensitivity only in the forward receptor calculation. Do not fit ALAN amounts, PRC amplitudes or empirical vertical scalings again in 2E.

2E v02 from `fit_paper1_fig02e.py` is an exploratory PRC-only target-matching calculation, excluded from the main Figure 2. Preserve it for provenance, but do not substitute its amounts (Cottage HPS1.987/LED1.218; museum HPS4.458/LED2.731) into the pattern-fit narrative. Use exact source values from 2B/C reports instead: Cottage HPS0.9249100449464335/LED0.8341786290122036; museum HPS2.2735800208431587/LED2.0505473749572296.

Measured camera-green PRC is labelled as a proxy and need not coincide with the spider-spectral prediction. Primary Figure2E consistency criterion is the same physical fitted light amounts as2B/C, not an extra fit to that proxy. Peak-relative presentation compares PRC strengths, not absolute compass orientation.


Documentation and method-selection record updated. No numerical recalculation is required to restore2E v01: its runner already uses the exact2B/C amounts and checks source hashes and reproduced camera predictions. Preserve v01/v02 artifacts; no original reports, arrays or figures modified by this documentation correction. Artwork itself has not received a new approval in this step.

# Figure 2E: model-assisted spectral correction (candidate v03)

Keep the original spatial-pattern-fitted HPS and LED amounts from Figure 2B/C fixed. Do not fit PRC curves. Run `python src/plot_paper1_fig02e_corrected.py` from the repository root. Defaults read `data/processed/paper1_fig02_jones_01` and write fresh numerical output `data/processed/paper1_fig02e_spectral_correction_01` and artwork `figures/paper1/fig02e/v03`.

Single camera-green data cannot uniquely recover spider-weighted Stokes. This candidate transports measured I using the scenario model ratio I_spider/I_camera and measured complex Q+iU using the corresponding complex polarized-Stokes ratio. This assumes measured/model multiplicative residuals are achromatic. It retains empirical residuals, but agreement is model-assisted, not independent validation: exact camera-model agreement implies exact spider-model agreement by construction.

Use one common intersection of the original field and finite physical corrected Stokes under BOTH scenarios. Report undefined and nonphysical exclusions; do not clip or interpolate. Recalculate the uncorrected camera curve on the same support, retaining the original-support result in JSON. Sum Stokes before calculating receptor contrast. Display amplitudes relative to each curve's own peak, with no absolute analyzer-zero claim.

The comparison CSV records original fixed amounts, uncorrected/corrected/predicted maximum PRC, correction shift, residual and support counts. Production results require the EcoVis source arrays. Candidate artwork remains pending review; previous versions are retained.

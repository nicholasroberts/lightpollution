# Figure 2D — photon spectral sensitivity

Generated on16December2026 using exact repository d850_elf_response.csv and existing spider_spectral_lunar.pigment_proxy. Existing single green-sensitive alpha-band proxy with peak510nm and UV amplitude0; no molecular RH1 identity asserted. D850 ELF green_photon_response normalized by maximum of full stored table, matching2B/C. Stored D850 sampled peak519nm. Plot400–700nm relative photon sensitivity; no extra wavelength factor in displayed curves. Saved CSV includes proportional energy-integration weights wavelength*photon_response for later PRC calculations, applied once in that context.

Run:

```sh
python src/plot_paper1_fig02d.py \
  --lamp-fit-root data/processed/paper1_fig02_jones_01
```

Default output data/processed/paper1_fig02d_sensitivity_01; verified versioned snapshot figures/paper1/fig02d/v01. PNG, editablePDF/SVG, spectral_sensitivities.csv and full response/model/script hash provenance. Existing archives never overwritten. With --lamp-fit-root both saved Cottage/museum camera-response hashes must match before rendering. Without flag, panel uses repository response but does not assert local2B/C fit-hash validation.

This panel explains photon weighting already used for camera predictions and the pigment proxy used for subsequent spider PRC. It does not modify light amounts or fit parameters. Added polarizer is not included in published camera response calibration; spider curve is a declared proxy, not a measuredDrassodes receptor spectrum.

Validation: rendered locally from actual repository response and existing model module; inspected output PNG; PNG/PDF/SVG/CSV/provenance successfully archived with checksum verification. Full2B/C report-hash check is available in EcoVis command above; those source reports were not present locally for this render.

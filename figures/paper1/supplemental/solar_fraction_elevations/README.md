# Solar mixture weight versus source elevation — completed sites

Investigator requested comparison of fitted solar percentage against solar/lunar elevation using completed fits. Added src/plot_paper1_solar_fraction_elevations.py. Run from repository root; output figures/paper1/supplemental/solar_fraction_elevations/v01 (fresh directory).

Two scatter panels: solar percentage vs Sun elevation coloured by Moon elevation, and solar percentage vs Moon elevation coloured by Sun elevation. Site labels, same0–100 percent range, square outlines for boundary optima. No imposed trend line, empirical model or causal claim. Missing sites explicitly reported. All retained completed joint separation fits included regardless of quality; no quality-based filtering. Park EastHorrington/Gavarnie/Skillinge pending original RAWs.

Selection prefers latest numeric vNN within designated figure archive per site (fig01c/fig01d, supplemental02–08). Full reports discovered as solar_lunar_fit.json or nested joint_fit_results.json. Previous/backup archive paths excluded. If archive unavailable, only a unique completed processed fit is accepted; conflicting candidates stop rather than silently choosing by file timestamp. --selection JSON mapping site to exact report permits investigator-defined override. Duplicate identical lineages collapse. Full selected reports and hashes archived alongside CSV/JSON table and PNG/PDF/SVG plots.

Table includes both elevations, UTC, effective solar/lunar weights, shared separation, boundary flags, lunar/solar/combined withheld RMS, lunar-to-combined RMS improvement, withheld pair count, conditional block-omission ranges, observer caveat and source path/hash. Conditional ranges are not confidence intervals and not plotted as error bars. Source arrays/registrations/models not recalculated.

Interpretation: camera-green effective uniform-component mixture, not calibrated physical radiance fractions; onecapturepersite means date/location/sky conditions confound elevation. Small improvement over lunar-only (e.g. Wells) tempers weight interpretation. Do not infer a universal elevation law from this scatter.

Validation: syntax compiled; extracted actual uploaded Ounsdale/Wells reports including0percent boundary; tested latest archive version selection and rejection of conflicting processed fits. Complete16-site plot must run onEcoVis where the archived fit reports reside; no unobserved site values synthesized.

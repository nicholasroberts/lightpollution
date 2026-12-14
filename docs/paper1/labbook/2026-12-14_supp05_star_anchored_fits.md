# Supplementary Figure 5 — Waitrose and South Horrington, 2026-12-14

Investigator authorizes using the supplied star identifications to continue
north-up reconstruction and natural-pattern fitting. Reuse both sites'
checksum-verified linear camera-green registrations. No exposure registration
is repeated.

```bash
git pull --ff-only origin paper-1-polarization-model
python src/run_paper1_supp05.py
```

Default outputs:
- data/processed/paper1_natural_fit_supp05_01
- figures/paper1/supplemental/supp_fig05/v01

Requires PyEphem. Existing output directories are refused; if needed specify
--output and --figure-copy with fresh version paths.

The runner preflights both source locks, Stokes hashes, reference-image hashes,
analyzer evidence, capture UTC and fixed projection. It recomputes the accepted
star orientations (RMS1.3120° Waitrose;1.3035° South Horrington) and predicts Moon
pixels from stellar bearings and ephemeris. Neither is called an observed Moon.
Waitrose's Moon is near the horizon; South Horrington's previous bright source
is not independently confirmed by this operation.

Signed nominal analyzer correction is performed in fresh derived trees by the
existing helper: Waitrose retains U; South Horrington reverses U once.
Camera-to-sky reversed parity is independently established from stars.
Original registrations/arrays remain unchanged; no new visual acceptance of
every exposure overlay is manufactured.

Use unchanged Figure 1 fitter: pmax1, existing Wang horizon treatment,
no ALAN/dilution or extra atmospheric depolarization. Each site starts at70°
and jointly fits solar fraction and neutral separation shared by its solar
and lunar components. DoLP/AoP use identical final mixture and separation.
Same fitted separation in single-source comparison panels.

Four-row Figure 1-style comparison, viridis linear DoLP/romaO cyclic AoP,
north-up/east-left,60° field circle. Archive PNG/PDF/SVG, full fit reports and
diagnostics, summary CSV/JSON and checksums.
Summary includes solar/lunar elevations, solar azimuth, mixture, separation,
boundary flags, stellar RMS and held-out model errors for later elevation plot.

Validation: both accepted stellar solutions reproduced to numerical precision;
changed timestamps rejected; script compiles. Full image fits run on EcoVis.
MINI and slabhouse exposure registration repairs remain separate and pending.

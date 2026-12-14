# Remaining-site audit received — 2026-12-14

Read uploaded paper1_remaining_audit_01(2).zip. No model fits were performed.

| Site | NEFs found | Saved product assessment | Next action |
|---|---|---|---|
| minifactory | 12 | Green registration pending; 11.tif fails | Inspect saved overlay/residual for exposure 11; preserve passing transforms |
| Ounsdale | 12 | Retry pending; 2–12 fail | Registration repair; no usable green Stokes produced |
| Waitrose | 4 | Verified linear-green Stokes, numerical pass | Celestial anchor needed; Moon pixel missing |
| slabhouse | 12 | Retry pending; 4–9,11–12 fail | Registration repair |
| southhorrington | 12 | Verified linear-green Stokes, numerical pass | Review Moon candidate [406,650] and alignment |
| EastHorrington | none under canonical folder | Legacy Stokes checksums pass; analyzer_groups absent; no ephemeris | Reconcile source/RAW availability and legacy metadata |
| Gavarnie | none under canonical folder | Latest legacy Stokes checksums pass; analyzer_groups absent; no ephemeris | Reconcile source/RAW availability and legacy metadata |
| Skillinge | none under canonical folder | Latest legacy Stokes checksums pass; analyzer_groups absent | Reconcile source/RAW metadata; preserve earlier rejected streetlight warning |
| Wells | 12 | No saved registration lock | Establish new reference geometry/registration |

NEFs not found means this canonical-folder scan found none; it is not evidence
that no originals exist elsewhere. Legacy registered arrays are not discarded,
but cannot be treated as equivalent to the verified linear-green products.

Reference sheets were inspected. The South Horrington candidate is near the
left horizon; Waitrose has no obvious identified Moon. No new visual acceptance
is inferred from this inspection.

Fixed a display-only bug in audit_paper1_remaining_sites.py: log1p stretch
must be divided by log(101) for RGB previews, otherwise imshow clips RGB values
above1. This caused the legacy RGB previews to look blown out. No source array,
registration, checksum or fit is changed. Regenerate the audit in a fresh
directory to obtain usable RGB reference previews.

Next prioritize Waitrose/South Horrington celestial checks alongside targeted
registration diagnostics for MINI/Ounsdale/slabhouse.

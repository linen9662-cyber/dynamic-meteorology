# Dynamic Meteorology Framework — English Summary

The full framework is written in Chinese (my course notes, reviewed line by
line). This page summarises its structure and key content in English so
non-Chinese readers can see what it contains. Website:
https://linen9662-cyber.github.io/dynamic-meteorology/

## How it was built

- Source: four years of atmospheric-science course material at Nanjing
  University of Information Science and Technology (NUIST), restructured into
  a 16-subject knowledge system.
- The dynamic-meteorology volume was audited formula by formula: **167 issues
  found and fixed** (sign errors in derivations, reversed conclusions,
  missing applicability conditions, wrong constants), then re-audited until
  zero hard errors remained.
- Each subject is released only after the same audit; dynamic meteorology is
  first, 15 more subjects are in review.

## Structure of the dynamic-meteorology volume

1. **Knowledge map** — how the subject hangs together: governing equations →
   balance approximations → waves and instability → boundary layer →
   energetics.
2. **Governing equations and scale analysis** — primitive equations,
   Rossby-number scaling, when each term may be dropped and what that costs.
3. **Balance approximations** — geostrophic, gradient, cyclostrophic and
   thermal wind; ageostrophic wind and its role in adjustment.
   → Validated against ERA5 in
   [data validation #1](geostrophic-balance-era5/) and
   [#2](thermal-wind-era5/).
4. **Vortex dynamics** — vorticity equation, potential vorticity
   conservation, PV thinking and invertibility.
5. **Planetary boundary layer** — Ekman layer, turning angle, pumping,
   surface-layer similarity.
   → Validated in [data validation #3](ekman-spiral-era5/): the real turning
   angle is 10–20°, not the textbook 45°.
6. **Atmospheric energetics** — available potential energy, energy cycle,
   baroclinic conversion.
7. **Waves and stability** — gravity waves, Rossby waves and dispersion,
   barotropic/baroclinic instability, Eady and Charney models.
   → Rossby phase speeds validated in [data validation #7](rossby-waves-era5/).
8. **Exam-style problem bank** — worked derivations with the traps flagged
   (the audit found most errors exactly where students are examined).

## Companion data-validation series

Seven ERA5 studies test textbook theory and quantify familiar phenomena:
geostrophic balance, thermal wind, Ekman spiral, Arctic amplification,
atmospheric rivers, the western Pacific subtropical high, and Rossby-wave
phase speeds. See the repository README for headline numbers.

## Research interests

Arctic precipitation and cloud/precipitation physics; atmospheric dynamics.
Companion project: [arctic-precipitation-era5](https://github.com/linen9662-cyber/arctic-precipitation-era5)
— Arctic precipitation 1979–2024, +9.9 mm/decade (p = 3×10⁻⁸).

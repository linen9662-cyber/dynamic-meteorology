# How geostrophic is the real atmosphere?

Geostrophic balance — Coriolis force against the pressure-gradient force — is the
first approximation every dynamics course teaches. This project measures how well
it actually holds in ERA5 reanalysis: where, at what height, and by how much does
the real wind depart from the geostrophic wind?

## Data and method

- **Data**: ERA5 via the public ARCO-ERA5 archive (Google Cloud, no account
  needed). Variables: `u`, `v`, geopotential on pressure levels.
- **Sampling**: 12 times in 2024 (15th of each month, 12 UTC), levels 850 and
  500 hPa, subsampled from 0.25° to ~1° (every 4th grid point).
- **Geostrophic wind** from geopotential height Z = Φ/g on the sphere:
  u_g = −(g/f) ∂Z/∂y, v_g = (g/f) ∂Z/∂x, centred differences,
  dx = a·cosφ·dλ, dy = a·dφ.
- **Diagnostics**: ageostrophic wind **V**_a = **V** − **V**_g; the
  non-geostrophic fraction |**V**_a|/|**V**|; the angle between **V** and
  **V**_g. Points with |latitude| < 5° are masked (f → 0, geostrophy is not
  defined there), and ratio/angle statistics exclude calm points
  (|**V**| < 2 m/s). All statistics are medians over the 12 sample times and
  all longitudes in each latitude band.

## Key findings

**Midlatitude free troposphere: balance holds to ~15–20%.**
At 500 hPa in 35–60°, the median ageostrophic fraction is **0.18 (NH)** and
**0.14 (SH)**, and the wind direction departs from geostrophic by only
**5.4° / 4.0°** (median). The Southern Ocean storm track is the most
geostrophic region on Earth in this sample — no continents, strong zonal flow.

**The boundary layer is measurably less geostrophic.**
At 850 hPa the midlatitude fraction rises to **0.28 (NH)** and **0.16 (SH)**,
with turning angles of 9.1° / 5.1° — surface friction turning the wind across
the isobars, exactly as Ekman theory says. The NH excess over SH at 850 hPa
(0.28 vs 0.16) is the continental signal: more land, more friction and
orography. At 500 hPa the hemispheres nearly agree (0.18 vs 0.14).

**The tropics are not geostrophic at all.**
In 5–20° the median fraction is **0.60–0.70** at both levels in both
hemispheres, with turning angles of 22–26°: the "correction" is as large as
the wind itself. As f → 0 the geostrophic formula amplifies small height
gradients into meaningless winds; tropical dynamics needs a different balance
(weak temperature gradient, convective momentum transport).

**Subtropics are the transition**: 0.41/0.40 at 850 hPa, 0.29/0.25 at 500 hPa
(NH/SH) — subtropical highs are weak-wind, curved-flow regimes where the
gradient-wind correction matters.

**High latitudes split by surface type.** NH 60–85° is quite geostrophic
(0.21 at 850 hPa, 0.16 at 500 hPa). SH 60–85° at 850 hPa jumps to **0.36** —
that band is mostly Antarctica, where the 850 hPa surface intersects the ice
sheet topography and katabatic drainage flows are strongly ageostrophic. At
500 hPa, above the ice sheet, SH returns to 0.16.

**Seasonality is weak in the fraction.** Midlatitude medians barely move
between DJF and JJA samples (500 hPa: 0.16 vs 0.17; 850 hPa: 0.20 vs 0.21) —
winter winds are stronger, but so are their geostrophic parts; the *fraction*
is set by geometry (Rossby number), not by season.

**Hotspots trace terrain.** The largest 500 hPa fractions sit over the
Tibetan Plateau (median 3.75 at 35°N, 78°E), the Hengduan Mountains, the
Andes and the Mexican Plateau — places where the pressure surface itself
intersects the ground and ERA5 values are extrapolated below terrain. The map
below outlines the Rockies, Andes, Tibet, Greenland and Antarctica without
any coastline data: orography is where geostrophy goes to die (and where
pressure-level diagnostics need a terrain mask).

### Numbers at a glance (median |Va|/|V| [IQR], median angle)

| Band | NH 850 | NH 500 | SH 850 | SH 500 |
|---|---|---|---|---|
| Tropics 5–20° | 0.60 [0.34–1.11], 21.8° | 0.69 [0.40–1.18], 25.6° | 0.61 [0.35–1.06], 22.5° | 0.70 [0.40–1.19], 26.4° |
| Subtropics 20–35° | 0.41 [0.24–0.71], 14.5° | 0.29 [0.17–0.49], 9.4° | 0.40 [0.24–0.63], 14.1° | 0.25 [0.14–0.42], 8.1° |
| Midlatitudes 35–60° | 0.28 [0.15–0.50], 9.1° | 0.18 [0.11–0.30], 5.4° | 0.16 [0.09–0.28], 5.1° | 0.14 [0.08–0.23], 4.0° |
| High latitudes 60–85° | 0.21 [0.12–0.37], 6.7° | 0.16 [0.10–0.26], 4.6° | 0.36 [0.16–0.85], 11.3° | 0.16 [0.10–0.26], 4.7° |

## Figures

![Ageostrophic fraction map](figures/fig1_ageostrophic_fraction_map.png)

*Median |Va|/|V| over the 12 sample times (smoothed, capped at 0.6). Dark
red bands in the tropics, terrain hotspots at 850 hPa (Tibetan Plateau,
Andes), and a much quieter 500 hPa field outside the tropics and Tibet.
Grey band: |lat| < 5°, masked.*

![Zonal profile](figures/fig2_zonal_profile.png)

*Zonal-median fraction vs latitude. The fraction collapses from >1 near the
equator to ~0.15 in the storm tracks; the 850 hPa excess at high southern
latitudes is Antarctica.*

![Latitude bands](figures/fig3_latitude_bands.png)

*Band medians with interquartile ranges. Note the NH–SH gap at 850 hPa in
midlatitudes (continents) and its absence at 500 hPa.*

## Limitations

- **Sparse sampling**: 12 snapshots in one year. Medians over ~10⁵ grid points
  per band are stable, but seasonal contrasts (3 snapshots per season) are
  indicative only, and 2024-specific anomalies are not separated.
- **~1° grid**: gradients computed after subsampling smooth small-scale
  structure; at native 0.25° the fraction would be somewhat larger,
  especially near fronts and terrain.
- **No terrain mask**: pressure levels below ground (Tibet, Andes, Antarctica
  at 850 hPa) contain extrapolated values; hotspot magnitudes there are
  diagnostic artifacts, flagged as such above.
- ERA5 is a model–observation blend; its winds and mass field are not fully
  independent, so this measures balance *within* the reanalysis.

## Reproduce

```bash
pip install numpy xarray netCDF4 matplotlib "zarr<3" fsspec
python analysis.py   # downloads the subset on first run (~20 min), then caches it
```

The script downloads the sampled subset from ARCO-ERA5, caches it to
`data/era5_subset.nc`, recomputes all diagnostics, redraws the figures and
prints every number quoted above (also saved to `data/stats.json`).

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion project: Arctic precipitation from ERA5 (1979–2024).*

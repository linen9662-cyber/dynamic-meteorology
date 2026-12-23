# The Ekman spiral in the real atmosphere

Classical Ekman theory — constant eddy viscosity, no stratification, no
baroclinicity — predicts the surface wind blows **45°** across the isobars
from the geostrophic wind, veering steadily with height through the boundary
layer. Every dynamics course teaches it; almost nobody quotes the real
number. This project measures the actual turning between 1000 and 850 hPa in
ERA5, split by land/ocean, latitude band and season.

## Data and method

- **Data**: ERA5 via the public ARCO-ERA5 archive (no account needed).
  Variables: `u`, `v` at 1000/975/950/925/900/850 hPa, land–sea mask.
- **Sampling**: 4 seasonal snapshots in 2024 (15th of Jan/Apr/Jul/Oct,
  12 UTC), ~1° grid. (Pressure-level chunks are large; four snapshots keep
  the download modest — see Limitations.)
- **Turning angle**: wind direction (bearing) at 850 hPa minus that at
  1000 hPa, sign-flipped in the Southern Hemisphere so positive always means
  "Ekman sense" (veering with height in NH, backing in SH). 850 hPa is the
  reference "top of boundary layer" level, not the true geostrophic wind.
- **Masking**: |latitude| < 15°, 850 hPa speed < 3 m/s or 1000 hPa speed
  < 1 m/s excluded. Land/ocean from ERA5 land–sea mask (> 0.5 = land).
  Statistics are medians over snapshots and grid points in each group.

## Key findings

**The real turning angle is 10–20°, not 45°.** In midlatitudes (35–60°) the
median 1000→850 hPa turning is **9.5° over ocean** and **20.1° over land** —
a factor of 2–5 smaller than classical Ekman. The textbook spiral assumes
neutral stratification and height-constant eddy viscosity; the real boundary
layer is usually well mixed, which keeps the wind much closer to geostrophic
through most of its depth.

**Land turns twice as much as ocean, and slows far more.** Midlatitude median
1000/850 hPa speed ratio is **0.80 over ocean vs 0.39 over land** (the land
figure is dragged down by terrain, where 1000 hPa is below ground — see
Limitations). Roughness and stable nocturnal layers over continents produce
the stronger frictional signature Ekman theory describes qualitatively.

**Turning grows poleward over ocean** (6.2° at 15–35°, 9.5° at 35–60°,
14.2° at 60–75°), as f increases and the boundary layer shallows relative to
the 1000–850 hPa layer. Over land the subtropical band barely turns at all
(3.3°), where deep convective mixing and weak pressure gradients dominate.

**Season matters over land, not over ocean.** Midlatitude land turning is
**30.6° in the January snapshot vs 9.9° in July** — winter stable boundary
layers decouple the surface wind, summer convection mixes momentum down.
Ocean turning is nearly identical (10.3° vs 9.6°): the marine boundary layer
has no strong diurnal/seasonal stability cycle at 12 UTC sampling.

**The profile is bottom-heavy.** Over midlatitude ocean, half the total
turning happens below 950 hPa (−10° at 1000, −7° at 975, −4° at 950, −2° at
925 hPa relative to 850); over land the turning is spread through the whole
layer (−20°, −18°, −14°, −9°, −5°). The real spiral is compressed against
the surface, unlike the evenly-wound classical solution.

### Numbers at a glance (medians)

| Group | Turning 1000→850 hPa | Speed ratio 1000/850 |
| --- | --- | --- |
| Ocean 15–35° | 6.2° | 1.02 |
| Ocean 35–60° | 9.5° | 0.80 |
| Ocean 60–75° | 14.2° | 0.75 |
| Land 15–35° | 3.3° | 0.67 |
| Land 35–60° | 20.1° | 0.39 |
| Land 60–75° | 15.0° | 0.59 |
| Land 35–60°, Jan / Jul | 30.6° / 9.9° | — |
| Ocean 35–60°, Jan / Jul | 10.3° / 9.6° | — |

Interquartile ranges are wide (e.g. midlatitude ocean −1° to +22°): the
median spiral is a statistical construct, and individual profiles often turn
the "wrong" way under baroclinic or convective conditions.

## Figures

![Turning angle map](figures/fig1_turning_angle_map.png)

*Median turning angle. Continents and high latitudes turn most; subtropical
oceans least. Nothing on the map approaches the classical 45° as a median.*

![Ekman profile](figures/fig2_ekman_profile.png)

*Median direction relative to 850 hPa by level, midlatitudes. The dotted
line marks the classical Ekman 45° for scale.*

![Land vs ocean bands](figures/fig3_land_ocean_bands.png)

*Turning angle and surface slowdown by latitude band and surface type.*

## Limitations

- **Four snapshots only** (one per season, 12 UTC): seasonal contrasts are
  single-day samples, and the diurnal cycle over land is not resolved.
- **1000 hPa is not the surface**: over elevated terrain it lies below ground
  and ERA5 values are extrapolated, inflating land slowdown/turning; over
  ocean it sits ~100 m above the sea, missing the lowest part of the spiral.
- **850 hPa ≠ geostrophic wind**: it still carries ageostrophic components
  (see the companion geostrophic-balance study), so turning relative to the
  true geostrophic direction would differ somewhat.
- ERA5's boundary-layer scheme shapes these profiles; this measures balance
  *within* the reanalysis, as with the companion studies.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib cartopy scipy "zarr<3" fsspec
python analysis.py   # downloads/caches the subset, redraws figures, writes data/stats.json
```

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion studies: geostrophic balance, thermal wind, Arctic amplification.*

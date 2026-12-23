# Thermal wind vs the real wind shear

The thermal-wind relation is the workhorse of synoptic meteorology: the
geostrophic wind shear between two pressure levels is set by the layer-mean
temperature gradient. This project measures how well that prediction matches
the **actual** ERA5 wind shear between 850 and 500 hPa — where, and by how
much, does the real shear depart from the thermal wind?

## Data and method

- **Data**: ERA5 via the public ARCO-ERA5 archive (Google Cloud, no account
  needed). Variables: `u`, `v`, geopotential at 850/500 hPa.
- **Sampling**: 12 times in 2024 (15th of each month, 12 UTC), ~1° grid —
  identical to the companion
  [geostrophic-balance study](../geostrophic-balance-era5/).
- **Layer-mean temperature** from the 850–500 hPa thickness via the
  hypsometric equation, T̄ = (Φ₅₀₀ − Φ₈₅₀) / (R_d ln(850/500))
  (global mean T̄ = 265.8 K in this sample).
- **Thermal shear** from ∂**V**_g/∂ln p = −(R_d/f) **k** × ∇T̄, integrated
  over ln(500/850); **actual shear** = **V**(500) − **V**(850).
- **Diagnostics**: relative error |actual − thermal| / |actual|, the angle
  between the two shear vectors, and the magnitude ratio
  |thermal| / |actual|. Points with |latitude| < 5° or |actual shear| < 3 m/s
  are masked. Statistics are medians over the 12 sample times.

## Key findings

**In midlatitudes the thermal wind gets the shear magnitude almost exactly
right, but the vector only to ~30%.** At 35–60° the median magnitude ratio is
0.98 in both hemispheres — the temperature gradient predicts *how much* shear
there is — yet the median relative vector error is **0.35 (NH)** and
**0.30 (SH)**, with a median direction error of **11.2° / 9.1°**. The missing
part is the ageostrophic shear: boundary-layer friction at 850 hPa plus
curvature and acceleration effects that geostrophy ignores.

**The Southern Ocean is again the most "textbook" region.** SH midlatitudes
beat NH on every metric (error 0.30 vs 0.35), consistent with the
geostrophic-balance result: fewer continents, less friction, more zonal flow.

**The tropics fail completely.** At 5–20° the median relative error is
**0.82 (NH) / 0.78 (SH)** and the direction error ~30°: with f → 0 the
thermal-wind formula amplifies weak temperature gradients into shear that the
real (convectively driven) atmosphere does not have. Interestingly the
magnitude ratio stays near 1.06–1.08 — right size, wrong direction.

**High latitudes split by surface.** NH 60–85° is the best-behaved band of all
(error 0.28, angle 8.9°), while SH 60–85° degrades to 0.39 / 13.1° — that band
is mostly Antarctica, where the 850 hPa surface intersects the ice sheet and
katabatic drainage adds strongly ageostrophic shear.

**Seasonality is weak.** Midlatitude relative error barely moves between DJF
and JJA samples (NH 0.35 vs 0.35; SH 0.28 vs 0.31): winter baroclinicity makes
both the thermal and the actual shear larger together.

### Numbers at a glance (medians)

| Band | NH rel. error | NH angle | SH rel. error | SH angle | \|thermal\|/\|actual\| (NH/SH) |
| --- | --- | --- | --- | --- | --- |
| Tropics 5–20° | 0.82 | 31.3° | 0.78 | 30.2° | 1.08 / 1.06 |
| Subtropics 20–35° | 0.39 | 13.1° | 0.32 | 10.9° | 0.96 / 0.97 |
| Midlatitudes 35–60° | 0.35 | 11.2° | 0.30 | 9.1° | 0.98 / 0.98 |
| High lat 60–85° | 0.28 | 8.9° | 0.39 | 13.1° | 0.98 / 1.00 |

Median actual shear magnitude is ~10–13 m/s in the subtropics/midlatitudes
and ~7 m/s in the tropics.

## Figures

![Shear error map](figures/fig1_shear_error_map.png)

*Median relative error (top) and direction error (bottom). Error hotspots sit
over terrain (Tibetan Plateau, Rockies, Andes, Greenland, Antarctica) and in
the tropics; the Southern Ocean storm track is the quietest region.*

![Zonal profile](figures/fig2_zonal_profile.png)

*Zonal-median error vs latitude with interquartile range; DJF/JJA samples
nearly overlap outside the tropics.*

![Latitude bands](figures/fig3_latitude_bands.png)

*Band medians: relative error (rust) and direction error scaled by 1/100
(teal).*

## Limitations

- **Sparse sampling**: 12 snapshots in one year; seasonal contrasts rest on
  3 snapshots per season and are indicative only.
- **Thickness-derived T̄** is exact for the geostrophic shear by construction,
  so this test isolates the *ageostrophic* part of the real shear — it cannot
  detect errors in ERA5's own mass–wind consistency.
- **No terrain mask**: where 850 hPa is below ground (Tibet, Andes,
  Antarctica) ERA5 values are extrapolated; hotspot magnitudes there are
  partly diagnostic artifacts.
- **~1° grid**: gradients after subsampling smooth frontal structure; at
  native 0.25° the errors would be somewhat larger.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib cartopy scipy "zarr<3" fsspec
python analysis.py   # downloads/caches the subset, redraws figures, writes data/stats.json
```

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion studies: geostrophic balance, Ekman spiral, Arctic amplification.*

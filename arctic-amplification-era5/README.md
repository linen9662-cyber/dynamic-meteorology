# Arctic amplification and sea ice, 1979–2024

The Arctic is warming faster than the rest of the planet — but by how much,
in which season, and how tightly does that track the loss of sea ice? This
project pairs ERA5 2 m temperature (1979–2024) with the NSIDC Sea Ice Index
to quantify all three. It is the companion to the
[Arctic precipitation study](https://github.com/linen9662-cyber/arctic-precipitation-era5),
which found Arctic precipitation increasing at +9.9 mm/decade over the same
period: a warmer, moister, less icy Arctic.

## Data and method

- **Temperature**: ERA5 2 m temperature via the public ARCO-ERA5 archive
  (no account needed), sampled on the 15th of Jan/Apr/Jul/Oct at 12 UTC each
  year 1979–2024 on a ~2° grid. These are **seasonal snapshots, not monthly
  means** — trends are robust over 46 years, but individual years are noisy.
- **Regions**: Arctic = north of 66.5°N (same domain as the precipitation
  study), area-weighted by cos(latitude); global mean likewise.
- **Sea ice**: NSIDC Sea Ice Index v4 (G02135) monthly extent, downloaded
  as CSV; annual/March/September series 1979–2024. Missing-value codes
  (−9999) are filtered.
- **Statistics**: ordinary least-squares trends per decade with 95%
  confidence intervals (OLS slope standard error, t-distribution) and
  exact p-values;
  Pearson correlations between annual Arctic temperature anomaly and annual
  ice extent, including 1–2 year lags and a detrended version.

## Key findings

**The Arctic is warming ~3.8× faster than the globe.** Over 1979–2024 the
snapshot-sampled trend is **+0.74 K/decade (95% CI +0.56 to +0.92,
p = 1.9×10⁻¹⁰)** for the Arctic (>66.5°N) versus
**+0.20 K/decade (95% CI +0.17 to +0.23, p = 1.2×10⁻¹⁶)** globally. That ratio sits at the high end
of published amplification estimates, partly because the domain is the
high Arctic rather than 60–90°N and the sampling is snapshot-based.

**Amplification is an autumn phenomenon.** By snapshot month the ratio is
**×5.7 in October** (Arctic +1.38 K/decade, 95% CI +1.13 to +1.63),
×4.5 in April (+0.76, 95% CI +0.39 to +1.13), ×2.9 in January
(+0.59, 95% CI +0.17 to +1.01) and only **×1.3 in July**
(+0.23, 95% CI +0.14 to +0.33, vs +0.18 globally). In summer the melting
ice surface pins temperatures near 0 °C; in autumn the open water left by
summer melt releases its stored heat to the atmosphere — the classic
seasonal fingerprint of ice–albedo feedback.

**Sea ice is retreating in every season, fastest in September.** Annual-mean
extent trend is **−0.51 million km²/decade** (95% CI −0.56 to −0.46,
p = 2.5×10⁻²²), September **−0.78** (95% CI −0.90 to −0.66,
p = 3.2×10⁻¹⁷), March −0.37 (95% CI −0.43 to −0.32, p = 1.5×10⁻¹⁶). September extent averaged 7.21 million km² in
1979–1988 and 4.57 million km² in 2015–2024 — more than a third gone.

**Warm years are low-ice years, even beyond the shared trend.** Annual Arctic
temperature anomaly vs annual ice extent gives **r = −0.88**; after removing
both linear trends the year-to-year coupling remains **r = −0.73**
(p = 2.0×10⁻⁸). Lagging ice 1–2 years behind temperature weakens the correlation
(r = −0.78, −0.75), so the coupling is essentially contemporaneous at annual
resolution.

### Numbers at a glance

| Quantity | Value |
| --- | --- |
| Arctic warming trend (>66.5°N) | +0.74 K/decade (95% CI +0.56 to +0.92) |
| Global warming trend | +0.20 K/decade (95% CI +0.17 to +0.23) |
| Amplification ratio (annual) | ×3.8 |
| Amplification by month (Jan/Apr/Jul/Oct) | ×2.9 / ×4.5 / ×1.3 / ×5.7 |
| Ice extent trend, annual / Sep / Mar | −0.51 (−0.56 to −0.46) / −0.78 (−0.90 to −0.66) / −0.37 (−0.43 to −0.32) M km²/decade, 95% CI |
| Sep extent, 1979–88 → 2015–24 mean | 7.21 → 4.57 M km² |
| Corr(Arctic T anomaly, ice extent) | r = −0.88 (detrended −0.73) |

## Figures

![Temperature anomalies](figures/fig1_temperature_anomalies.png)

*Arctic vs global 2 m temperature anomalies (1979–2010 baseline). Arctic
year-to-year swings are large — snapshot sampling plus real variability —
but the trend separation after ~2000 is unmistakable.*

![Seasonal amplification](figures/fig2_seasonal_amplification.png)

*Warming trend by snapshot month. October dominates; July barely amplifies.*

![Sea ice](figures/fig3_sea_ice.png)

*Top: NSIDC extent series. Bottom: annual ice extent vs Arctic temperature
anomaly, coloured by year — the cloud migrates down-right over time.*

## Limitations

- **Snapshot sampling**: four days per year stand in for seasonal means.
  Trends over 46 years are stable, but single-year anomalies (e.g. the 2016
  spike) are weather, not climate; amplification ratios would shift somewhat
  with full monthly means.
- **ERA5 Arctic temperatures** rely on sparse observations and model physics,
  especially over sea ice in winter; the reanalysis is not an independent
  measurement.
- **Correlation is not mechanism**: temperature and ice extent share drivers
  (circulation, ocean heat transport) beyond the local feedback; the
  detrended correlation shows coupling, not causation direction.
- Extent (≥15% concentration) is not ice volume/thickness, which has declined
  faster.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib scipy "zarr<3" fsspec
python analysis.py   # downloads/caches ERA5 t2m + NSIDC CSVs, redraws figures
```

Cached inputs: `data/era5_t2m.nc` (~12 MB) and `data/nsidc_extent.csv`;
key numbers in `data/stats.json`.

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion studies: geostrophic balance, thermal wind, Ekman spiral, and
[Arctic precipitation 1979–2024](https://github.com/linen9662-cyber/arctic-precipitation-era5).*

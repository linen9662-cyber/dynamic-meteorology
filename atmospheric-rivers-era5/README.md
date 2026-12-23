# Atmospheric-river landfalls: North America vs East Asia, ERA5 2024

Atmospheric rivers — narrow corridors of intense integrated water vapour
transport (IVT) — are textbook deliverers of midlatitude coastal
precipitation. This project applies the simplest possible detector
(IVT > 250 kg m⁻¹ s⁻¹, the classic Ralph et al. threshold) to two
contrasting coasts in ERA5 for 2024: the North America west coast, where
landfalling atmospheric rivers are a winter phenomenon, and the East
Asia coast, where the summer monsoon drives the moisture transport. The
contrast turns out to be the result: the same threshold that cleanly
picks out episodic winter landfalls in North America counts the broad
monsoon moisture plume (and tropical-cyclone surges) in East Asia, which
is exactly why operational atmospheric-river catalogues add geometry
criteria on top of an IVT threshold.

## Data and method

- **IVT**: ERA5 vertical integral of eastward/northward water vapour
  flux (kg m⁻¹ s⁻¹) plus total precipitation, from the public ARCO-ERA5
  archive (no account needed), sampled at **12 UTC every 3rd day of
  2024 (122 samples, 1 Jan–29 Dec)** on a ~1° grid (every 4th 0.25°
  point). Only two map regions are kept (North America 18–62°N,
  165–95°W; East Asia 12–58°N, 85–160°E). Sampling was reduced from
  daily to every 3rd day because ARCO-ERA5 stores each hour as one
  global chunk (~8 MB for the three variables), so 366 daily samples
  would download ~2.9 GB even though only two regions are retained;
  122 samples keep the download near 1 GB.
- **Coastal boxes**: North America 33–49°N, 125–117°W (California to
  Washington); East Asia 24–41°N, 118–131°E (South China / East China
  Sea / Korea / southern Japan).
- **Landfall-proxy day**: a sampled day on which at least **25% of the
  coastal-box area** (cosine-latitude weighted) has IVT > 250 kg m⁻¹ s⁻¹.
  This is a threshold-only proxy — no length/width/direction geometry as
  in the Guan & Waliser or ARDT catalogues. Annual/monthly day counts
  are estimates: sampled-day fractions scaled to the calendar period.
- **Precipitation**: ERA5 total precipitation is the 1-hour accumulation
  ending 12 UTC, sampled on the same days — a sampled-hour statistic,
  not a daily total.

## Key findings

**Opposite seasons.** North America landfall-proxy days are a
late-autumn/winter phenomenon: **11 of 122 sampled days, ≈33 days in
2024**, peaking in **November (≈15 estimated days)**, then December
(≈9), with essentially none from February to September in the samples
(one June sample aside). East Asia is the mirror image: **61 of 122
sampled days, ≈183 estimated days**, peaking in **July (all 10 samples;
≈31 days)** and June (≈27), with none in December. By calendar season
the landfall fraction is 20% (SON) and 13% (DJF) vs 3% (JJA) for North
America, and **81% (JJA)** vs 23% (DJF) for East Asia.

**The East Asia number is not an atmospheric-river count.** A threshold
detector cannot distinguish a narrow atmospheric river from the broad
summer-monsoon moisture plume or a tropical-cyclone surge, and East
Asia in summer is all three. The strongest sampled day makes the point:
**26 July 2024, coastal-box-mean IVT 992 kg m⁻¹ s⁻¹** (box maximum
1892, 97% of the box above threshold), with the transport almost purely
southerly (mean northward flux 919 vs eastward −63 kg m⁻¹ s⁻¹) — a
monsoon/typhoon-season surge, not a classic extratropical atmospheric
river. North America's strongest sample, **31 January 2024**
(box-mean IVT 347, box maximum 1024, 56% of the box above threshold,
also strongly southerly ahead of the coast), is the episodic winter
landfall the textbook describes. Geometry criteria are not a refinement
in monsoon regions; they are what makes the catalogue mean anything.

**East Asia's transport is systematically stronger.** Median daily
coastal-box-mean IVT is **182 vs 96 kg m⁻¹ s⁻¹** (East Asia vs North
America), the 90th percentile 438 vs 190, and 11.7% of East Asian
gridpoint-days exceed 500 kg m⁻¹ s⁻¹ against 0.65% for North America
(~18×). The exceedance-frequency map (Fig. 1) shows why: offshore of
North America the >250 corridor sits over the northeast Pacific
(~40–50% of sampled days) and only its edge reaches the coast, whereas
the East Asia coastal box borders a subtropical ocean where IVT exceeds
250 on >60% of sampled days.

**Landfall days carry a disproportionate share of precipitation —
most sharply in North America.** In the sampled 12 UTC hour, North
America landfall-proxy days (9% of samples) account for **44% of the
sampled precipitation**, with a mean rate 7.8× other days
(0.45 vs 0.06 mm h⁻¹, box-mean). In East Asia landfall-proxy days
(50% of samples) account for 81% of sampled precipitation at 4.2× the
rate of other days (0.26 vs 0.06 mm h⁻¹). The North America figure is
the textbook atmospheric-river precipitation concentration, recovered
with a one-line detector; the East Asia figure mostly restates that
the monsoon season is wet.

**Counts are definition-sensitive.** Relaxing the landfall criterion to
≥10% of the box above threshold raises sampled landfall days from
11 → 26 (North America) and 61 → 87 (East Asia); tightening to ≥50%
drops them to 2 and 31. Any single "landfall days per year" number
without its exact definition is not comparable across studies.

### Numbers at a glance

| Quantity | North America west coast | East Asia coast |
| --- | --- | --- |
| Landfall-proxy days sampled (of 122) | 11 | 61 |
| Estimated landfall-proxy days, 2024 | ≈33 | ≈183 |
| Peak month (estimated days) | Nov (≈15) | Jul (≈31) |
| Landfall fraction, DJF / JJA | 13% / 3% | 23% / 81% |
| Median daily box-mean IVT (kg m⁻¹ s⁻¹) | 96 | 182 |
| 90th percentile box-mean IVT | 190 | 438 |
| Gridpoint-days with IVT > 500 | 0.65% | 11.7% |
| Strongest sampled day (box-mean IVT) | 31 Jan 2024 (347) | 26 Jul 2024 (992) |
| Largest gridpoint IVT in box | 1024 (31 Jan) | 2750 (28 Aug) |
| Share of sampled precip. on landfall days | 44% (9% of days) | 81% (50% of days) |
| Precip. rate ratio, landfall vs other | 7.8× | 4.2× |

## Figures

![IVT exceedance frequency](figures/fig1_ivt_exceedance_frequency.png)

*Fraction of sampled days with IVT above the 250 kg m⁻¹ s⁻¹
atmospheric-river threshold. North America's corridor is offshore in
the northeast Pacific; East Asia's coast borders a subtropical ocean
that is above threshold most of the time. Black boxes are the coastal
statistics regions.*

![Monthly landfall days](figures/fig2_monthly_landfall_days.png)

*Estimated landfall-proxy days by month (every-3rd-day samples scaled
to month length). Winter/autumn peak in North America, summer peak in
East Asia. Monthly values rest on ~10 samples each, so individual
months (e.g. East Asia in February) are noisy.*

![Landfall series and intensity](figures/fig3_landfall_series_intensity.png)

*Top: sampled landfall episodes through 2024 — episodic spikes in
North America, a sustained summer plateau in East Asia. Bottom:
intensity distribution of daily box-mean IVT; East Asia's median is
nearly double North America's, with a long monsoon/typhoon tail.*

## Limitations

- **Threshold-only detector**: no atmospheric-river geometry
  (length, width, orientation, poleward transport) is imposed, so
  East Asia counts include the monsoon plume and tropical cyclones,
  and broad North Pacific storm moisture can count in North America.
  Compare with geometry-based catalogues (Guan & Waliser; ARDT)
  before quoting either count as an atmospheric-river frequency.
- **Sampling**: 12 UTC every 3rd day (122 samples) misses short
  landfalls between samples and at other hours; monthly estimates use
  ~10 samples, so a single sampled day is ~3 estimated days in a
  month. Annual estimates inherit binomial sampling noise of roughly
  ±10 days (North America) and ±17 days (East Asia) at 1σ — treat
  ≈33 and ≈183 as order-of-magnitude, definition-dependent figures.
- **One year, one threshold, two boxes**: 2024 is not a climatology;
  the fixed 250 kg m⁻¹ s⁻¹ threshold (rather than a local percentile)
  favours moist subtropical coasts; and the coastal boxes mix ocean,
  coast and inland grid points, so counts move substantially with box
  choice (see the sensitivity numbers above).
- **Precipitation** is a single sampled hour (ending 12 UTC, i.e.
  early morning on the US west coast, evening in East Asia) from the
  ERA5 model forecast, not observed daily rainfall; shares and ratios
  are sampled-hour statistics.
- **~1° grid**: narrow atmospheric-river cores are smoothed, so
  gridpoint maxima are lower bounds on true peak IVT.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib scipy cartopy "zarr<3" fsspec
python analysis.py   # downloads/caches ERA5 IVT + precip, redraws figures
```

The download is ~1 GB (122 sampled hours; ARCO-ERA5 chunks are global
fields) and is cached under `data/cache_days/` plus the combined
regional extract `data/era5_ivt_regions.nc` (~10 MB). **The cache is
not committed to the repository** (see `.gitignore`); key numbers are
in `data/stats.json`.

*Part of a dynamic-meteorology knowledge framework + data-validation
series (ERA5 data validation #5). Companion studies: geostrophic
balance, thermal wind, Ekman spiral, Arctic amplification and sea ice,
and [Arctic precipitation 1979–2024](https://github.com/linen9662-cyber/arctic-precipitation-era5).*

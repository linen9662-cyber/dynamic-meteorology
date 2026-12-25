# The western Pacific subtropical high, 1979–2022

The western Pacific subtropical high (WPSH) is the system that steers the East
Asian summer monsoon: where its ridge sits and how far west it reaches decide
where the mei-yu rain belt sits. Operational centres summarise it with indices
built on the 5880-gpm contour of 500-hPa geopotential height. This project
builds a 44-year version of those indices from ERA5 and asks: is the high
getting bigger, moving north, or reaching further west?

Short answer: **the 5880-gpm area has expanded robustly, the westward reach
has probably increased, and the ridge latitude shows no robust trend in this
sampling** — with the important caveat that a warming troposphere inflates a
fixed-height-contour area even if the circulation does not change.

## Data and method

- **Data**: ERA5 500-hPa geopotential, via the WeatherBench2 public copy of
  ERA5 (same reanalysis, conservatively regridded to 1.5°, 6-hourly, no
  account needed). The companion studies read the ARCO-ERA5 zarr directly,
  but that store is chunked as one hour × 37 levels × whole globe (154 MB per
  chunk), so 528 monthly samples would mean ~80 GB of chunk downloads for a
  regional subset. The WeatherBench2 chunks are ~7.6 MB. That store ends
  2023-01-10, so the series is **1979–2022**, not 1979–2024.
- **Sampling**: each calendar month is represented by the mean of the eight
  6-hourly fields in the 2-day window containing the 15th at 12 UTC (one
  chunk contains exactly those eight fields), over 90–180°E, 0–55.5°N.
  These are **2-day means, not monthly means** — indices carry synoptic noise
  that operational monthly-mean indices do not.
- **Height**: Z = Φ/g in gpm. The high is the largest connected Z ≥ 5880
  region.
- **Indices**: *area index* = area of that region inside 110–180°E,
  10.5–49.5°N (a CMA-like domain), in 10⁶ km²; *west ridge point* =
  westernmost longitude of the region within 15–40°N; *ridge latitude* =
  latitude of the maximum of the 120–150°E zonal-mean profile of the smoothed
  field, searched over 10.5–45°N; *intensity* = mean Z inside the contour;
  plus domain-mean Z as a thermal-expansion context series.
- **Summer values** are indices of the JJA-mean field (mean of the three
  monthly windows). Averaging the monthly *indices* instead is reported as a
  sensitivity check — it amplifies the 5880 threshold nonlinearity (a weak
  2-day window can have zero area). Trends are OLS per decade with 95% confidence intervals and exact
p-values; because annual indices may be autocorrelated, Newey–West
(HAC, lag 3) standard errors are also reported — residual lag-1
autocorrelation is small (−0.28 to +0.19) and no conclusion changes.

## Key findings

**The 5880 area has more than doubled between the first and last decades.**
The JJA area index trends at **+1.40 × 10⁶ km²/decade (95% CI +0.47
to +2.32, p = 0.004; Newey–West p = 0.009)**; the sensitivity variant
gives +1.37 (95% CI +0.67 to +2.07, p = 0.0003). Decadal means rise from
**4.0 × 10⁶ km² (1979–1988) to 8.6 × 10⁶ km² (2013–2022)**. In the
period-mean fields (Fig. 1) the enclosed area grows from 2.6 to
6.3 × 10⁶ km² and the western tip of the contour moves from **144°E
(1979–2000) to 132°E (2001–2022)**.

**Westward reach is increasing, but noisier.** The JJA west ridge point
averages 135.5°E and trends at **−3.2°/decade (95% CI −7.6 to +1.3,
p = 0.16, Newey–West p = 0.19, n = 40)**; four
summers (1981, 1984, 1986, 1994) have no 5880 contour at all in the JJA-mean
field and drop out, which biases this estimate. The sensitivity variant,
which keeps all 44 years, gives **−3.7°/decade (95% CI −6.8 to −0.6,
p = 0.021)**. The
westernmost summer is **1998 (97.5°E)** — also the joint-second-largest area
(14.5 × 10⁶ km²), the summer of the great Yangtze flood, when a strong,
westward-extended high held the rain belt over the basin. The easternmost
is 1989 (177°E, area 0.2 × 10⁶ km²). The three most recent summers
(2020–2022) all reach 112.5°E or further west.

**No robust northward ridge shift.** JJA ridge latitude averages 23.8°N and
trends at **+0.53°/decade (95% CI −0.23 to +1.28, p = 0.17)**; the
sensitivity variant gives +0.22°/decade (95% CI −0.51 to +0.94,
p = 0.55). The period-mean JJA ridge sits at 24°N in both
1979–2000 and 2001–2022 (July alone: 25.5°N → 27.0°N). Interannual scatter
(std 3.1°, range 12.0–28.5°N) swamps any trend at this sampling density —
a monthly-mean series would be needed to settle the question.

**Part of the area expansion is just rising heights.** Domain-mean 500-hPa
height trends at **+3.8 gpm/decade (95% CI +1.8 to +5.9,
p = 0.0006; Newey–West p = 0.0005)**, and year-to-year area
correlates with domain-mean height at **r = 0.70** (p = 9.3×10⁻⁸). A fixed 5880-gpm
threshold in a warming, thermally expanding troposphere encloses more area
even with an unchanged circulation, so the area trend is an upper bound on
any dynamical strengthening. Consistently, mean height *inside* the contour
trends only +0.6 gpm/decade (95% CI −0.5 to +1.8, p = 0.27). Area and
west ridge point are tightly coupled (r = −0.87, p = 4.1×10⁻¹³): bigger summers are westward summers.

**The seasonal cycle is the textbook one.** Area grows from
1.8 × 10⁶ km² in February to **7.6 × 10⁶ km² in July**; the ridge migrates
from 14.8°N in Jan/Feb to 21.4°N in June, jumps to 25.9°N in July and peaks
at 27.2°N in August, then retreats. That June→July northward jump is the
same transition that ends the mei-yu season over the Yangtze basin — the
ridge latitude climatology and the rain-belt calendar are two views of one
migration. (Qualitative correspondence only; no rainfall data are used here.)

**Interannual variability is large, and sampling inflates it.** JJA area
std is 4.2 × 10⁶ km² against a mean of 5.7; the strongest summers are 2021
(14.8), 1998 and 2010 (14.5 × 10⁶ km²). The four zero-area summers do not
mean the high vanished all summer — they mean the three sampled 2-day
windows were weak enough that their mean field never reached 5880 gpm.
Single-year values should be read as weather-contaminated, decadal means
and trends as the climate signal.

### Numbers at a glance (JJA, 1979–2022)

| Quantity | Mean | Trend/decade [95% CI] (p) | 1979–88 → 2013–22 | Extremes |
| --- | --- | --- | --- | --- |
| Area index (10⁶ km²) | 5.7 | **+1.40 [+0.47, +2.32] (0.004)** | 4.0 → 8.6 | max 2021: 14.8; zero 1981/84/86/94 |
| West ridge point (°E) | 135.5 | −3.2 [−7.6, +1.3] (0.16); −3.7 [−6.8, −0.6] (0.021)* | 138.0 → 129.0 | west 1998: 97.5; east 1989: 177.0 |
| Ridge latitude (°N) | 23.8 | +0.53 [−0.23, +1.28] (0.17) | 22.2 → 23.8 | max 1986: 28.5; min 1984: 12.0 |
| Domain-mean Z (gpm) | 5829 | **+3.8 [+1.8, +5.9] (0.0006)** | 5822 → 5836 | max 2021; min 1986 |
| Intensity, mean Z in contour (gpm) | 5890 | +0.6 [−0.5, +1.8] (0.27) | 5891 → 5891 | max 2003: 5901 |

\* Sensitivity variant (mean of monthly indices, n = 44); primary west-point
trend uses n = 40 summers with a 5880 contour.

## Figures

![JJA height field](figures/fig1_jja_height_field.png)

*JJA mean 500-hPa height for 1979–2000 vs 2001–2022 (2-day window means,
smoothed). The bold 5880-gpm contour encloses 2.6 vs 6.3 × 10⁶ km² and its
western tip moves from 144°E to 132°E. Heights are capped at 5760–5920 gpm.*

![JJA indices](figures/fig2_jja_indices_timeseries.png)

*Summer indices per year with OLS trend lines. Gaps in the west-ridge panel
are the four summers with no 5880 contour in the JJA-mean field. Note the
1998 westward extreme (97.5°E) and the cluster of large-area, far-west
summers after 2017.*

![Seasonal cycle](figures/fig3_seasonal_cycle.png)

*Monthly climatology 1979–2022 (whiskers/bands = 1 std across years). Area
peaks in July; the ridge jumps north between June and July. Winter west
ridge points use only years with a 5880 contour (February: 18/44) and are
shown for completeness, not interpretation.*

## Limitations

- **2-day windows, not monthly means**: each month is one 2-day mean around
  the 15th. Synoptic variability (a trough or tropical cyclone in the window)
  moves every index; single years and extremes are weather-contaminated, and
  four summers lose their 5880 contour entirely. Operational CMA indices use
  monthly-mean fields and are much smoother — values here are not directly
  comparable to theirs, only the definitions are analogous.
- **1979–2022, 1.5° grid**: the WeatherBench2 ERA5 copy ends 2023-01-10 and
  is conservatively regridded from 0.25° to 1.5°, which smooths height
  maxima and quantises the west ridge point and ridge latitude to 1.5°
  steps. The ARCO-ERA5 route used by the companion studies was impractical
  here (154 MB chunks, see Data and method).
- **Fixed-threshold indices in a warming climate**: rising 500-hPa heights
  (+3.8 gpm/decade domain-mean) mechanically expand the 5880 area. The area
  trend mixes thermal expansion with any circulation change; separating them
  needs a relative-threshold or streamfunction-based index.
- **Trend uncertainty**: 95% CIs and p-values are OLS, with
  Newey–West (lag 3) autocorrelation-robust p-values reported alongside
  (area 0.009, west ridge 0.19, domain-mean Z 0.0005 — no conclusion
  changes). Neither accounts for ERA5 observing-system changes over
  1979–2022.
- ERA5 is a model–observation blend; this measures the high *within* the
  reanalysis, as with the companion studies.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib cartopy scipy "zarr<3" fsspec
python analysis.py   # downloads/caches the subset, redraws figures, writes data/stats.json
```

First run downloads 528 monthly windows (~4 GB of WeatherBench2 chunks for a
~10 MB regional subset; resumable per month in `data/cache_months/`, cached
subset in `data/era5_z500_subset.nc`). The cache is **not committed to the
repository** — only `data/stats.json` is. Behind an HTTP proxy the script
sets `trust_env=True` for fsspec, as in the companion studies.

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion studies: geostrophic balance, thermal wind, Ekman spiral, Arctic
amplification, and
[Arctic precipitation 1979–2024](https://github.com/linen9662-cyber/arctic-precipitation-era5).*

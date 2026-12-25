# The western Pacific subtropical high, 1979–2024

The western Pacific subtropical high (WPSH) is the system that steers the East
Asian summer monsoon: where its ridge sits and how far west it reaches decide
where the mei-yu rain belt sits. Operational centres summarise it with indices
built on the 5880-gpm contour of 500-hPa geopotential height. This project
builds a 46-year version of those indices from ERA5 monthly-mean fields and
asks: is the high getting bigger, moving north, or reaching further west?

Short answer: **the 5880-gpm area has expanded robustly and its westward
reach has increased significantly, while the ridge latitude shows no trend**
— with the important caveat that a warming troposphere inflates a
fixed-height-contour area even if the circulation does not change.

## Data and method

- **Data**: ERA5 monthly-averaged reanalysis
  (`reanalysis-era5-pressure-levels-monthly-means` via the Copernicus Climate
  Data Store), 500-hPa geopotential, **1979–2024, all 552 months**, over
  90–180°E, 0–55°N at the native 0.25° grid. These are true monthly means,
  the same field type operational CMA indices are built from.
- **Height**: Z = Φ/g in gpm. The high is the largest connected Z ≥ 5880
  region.
- **Indices**: *area index* = area of that region inside 110–180°E,
  10.5–49.5°N (a CMA-like domain), in 10⁶ km²; *west ridge point* =
  westernmost longitude of the region within 15–40°N; *ridge latitude* =
  latitude of the maximum of the 120–150°E zonal-mean profile of the smoothed
  field, searched over 10.5–45°N; *intensity* = mean Z inside the contour;
  plus domain-mean Z as a thermal-expansion context series.
- **Summer values** are indices of the JJA-mean field (mean of the three
  monthly-mean fields). Averaging the monthly *indices* instead is reported
  as a sensitivity check. Trends are OLS per decade with 95% confidence
  intervals and exact p-values; because annual indices may be
  autocorrelated, Newey–West (HAC, lag 3) p-values are also reported —
  residual lag-1 autocorrelation ranges from −0.09 to +0.33 and no
  conclusion changes.

## Key findings

**The 5880 area has more than tripled between the first and last decades.**
The JJA area index trends at **+1.92 × 10⁶ km²/decade (95% CI +1.11
to +2.73, p = 2.1×10⁻⁵; Newey–West p = 0.0008)**; the sensitivity variant
gives +1.88 (95% CI +1.17 to +2.60, p = 3.7×10⁻⁶). Decadal means rise from
**3.0 × 10⁶ km² (1979–1988) to 11.0 × 10⁶ km² (2015–2024)**. In the
period-mean fields (Fig. 1) the enclosed area grows from 2.1 to
6.4 × 10⁶ km² and the western tip of the contour moves from **143.8°E
(1979–2001) to 133.0°E (2002–2024)**. Every summer from 2014 onward has an
area index above 6.6 × 10⁶ km²; before 2010 that happened only in 1998.

**Westward reach is increasing significantly.** The JJA west ridge point
averages 136.0°E and trends at **−4.2°/decade (95% CI −7.0 to −1.4,
p = 0.004, Newey–West p = 0.006, n = 41)**; five early summers (1984, 1985,
1994, 2001, 2008) have no 5880 contour at all in the JJA-mean field and drop
out, which if anything biases this estimate toward zero. The sensitivity
variant, which keeps all 46 years, gives **−4.4°/decade (95% CI −6.6 to
−2.3, p = 0.0002)**. The westernmost summer is **2024 (110.5°E)** — also the
largest area on record (17.6 × 10⁶ km²); the easternmost is 1986 (171.3°E,
area 0.3 × 10⁶ km²). 1998, the summer of the great Yangtze flood, still
stands out in the early record (114.8°E, area 12.2 × 10⁶ km²), when a
strong, westward-extended high held the rain belt over the basin.

**No northward ridge shift.** JJA ridge latitude averages 24.2°N and
trends at **+0.08°/decade (95% CI −0.18 to +0.34, p = 0.53)**; the
sensitivity variant gives +0.18°/decade (95% CI −0.29 to +0.65,
p = 0.45). The period-mean JJA ridge sits at 24.0°N in 1979–2001 and
24.3°N in 2002–2024 (July alone: 26.0°N → 26.8°N). With monthly-mean
fields the interannual scatter is small (std 1.1°, range 21.8–27.3°N), so
this null result is a real constraint, not a sampling artifact: the high is
expanding and reaching west, but its ridge is not migrating north.

**Part of the area expansion is just rising heights.** Domain-mean 500-hPa
height trends at **+4.7 gpm/decade (95% CI +3.2 to +6.1,
p = 7.3×10⁻⁸; Newey–West p = 2.7×10⁻⁵)**, and year-to-year area
correlates with domain-mean height at **r = 0.83** (p = 6.5×10⁻¹³). A fixed
5880-gpm threshold in a warming, thermally expanding troposphere encloses
more area even with an unchanged circulation, so the area trend is an upper
bound on any dynamical strengthening. Mean height *inside* the contour
trends at +1.4 gpm/decade (95% CI +0.7 to +2.1, p = 0.0005) — real, but
only about a third of the domain-mean rise, consistent with the contour
mostly expanding into air that used to sit just below 5880 gpm. Area and
west ridge point are tightly coupled (r = −0.85, p = 2.7×10⁻¹²): bigger
summers are westward summers.

**The seasonal cycle is the textbook one.** Area grows from
1.5 × 10⁶ km² in February–March to a broad summer maximum
(**6.6 × 10⁶ km² in June**, 6.2 in July, 5.6 in August); the ridge migrates
from 14.7°N in February to 21.5°N in June, jumps to 26.5°N in July and
peaks at 27.7°N in August, then retreats. That June→July northward jump is
the same transition that ends the mei-yu season over the Yangtze basin — the
ridge latitude climatology and the rain-belt calendar are two views of one
migration. (Qualitative correspondence only; no rainfall data are used here.)

**Interannual variability is large but no longer weather-contaminated.**
JJA area std is 4.4 × 10⁶ km² against a mean of 4.9; the strongest summers
are 2024 (17.6), 2023 (13.3) and 2020 (13.2 × 10⁶ km²), and five summers
(1984, 1985, 1994, 2001, 2008) have no 5880 contour in the JJA-mean field at
all — in those years the summer-mean high genuinely never reached 5880 gpm,
a statement monthly means can make and snapshot sampling cannot.

### Numbers at a glance (JJA, 1979–2024)

| Quantity | Mean | Trend/decade [95% CI] (p) | 1979–88 → 2015–24 | Extremes |
| --- | --- | --- | --- | --- |
| Area index (10⁶ km²) | 4.9 | **+1.92 [+1.11, +2.73] (2.1×10⁻⁵)** | 3.0 → 11.0 | max 2024: 17.6; zero 1984/85/94, 2001, 2008 |
| West ridge point (°E) | 136.0 | **−4.2 [−7.0, −1.4] (0.004)**; −4.4 [−6.6, −2.3] (0.0002)* | 143.4 → 123.6 | west 2024: 110.5; east 1986: 171.3 |
| Ridge latitude (°N) | 24.2 | +0.08 [−0.18, +0.34] (0.53) | 23.9 → 24.2 | max 2018: 27.3; min 1983: 21.8 |
| Domain-mean Z (gpm) | 5832 | **+4.7 [+3.2, +6.1] (7.3×10⁻⁸)** | 5825 → 5844 | max 2024; min 1985 |
| Intensity, mean Z in contour (gpm) | 5886 | **+1.4 [+0.7, +2.1] (0.0005)** | 5885 → 5890 | max 2024: 5896 |

\* Sensitivity variant (mean of monthly indices, n = 46); primary west-point
trend uses n = 41 summers with a 5880 contour.

## Figures

![JJA height field](figures/fig1_jja_height_field.png)

*JJA mean 500-hPa height for 1979–2001 vs 2002–2024 (ERA5 monthly means,
smoothed). The bold 5880-gpm contour encloses 2.1 vs 6.4 × 10⁶ km² and its
western tip moves from 143.8°E to 133.0°E. Heights are capped at
5760–5920 gpm.*

![JJA indices](figures/fig2_jja_indices_timeseries.png)

*Summer indices per year with OLS trend lines. Gaps in the west-ridge panel
are the five summers with no 5880 contour in the JJA-mean field. Note the
1998 westward extreme (114.8°E), the run of large-area, far-west summers
after 2014, and 2024 as the record on both area and westward reach.*

![Seasonal cycle](figures/fig3_seasonal_cycle.png)

*Monthly climatology 1979–2024 (whiskers/bands = 1 std across years). Area
peaks in June–July; the ridge jumps north between June and July. Winter west
ridge points use only years with a 5880 contour (January–March: 17/46) and
are shown for completeness, not interpretation.*

## Limitations

- **Fixed-threshold indices in a warming climate**: rising 500-hPa heights
  (+4.7 gpm/decade domain-mean) mechanically expand the 5880 area. The area
  trend mixes thermal expansion with any circulation change; separating them
  needs a relative-threshold or streamfunction-based index. This is the main
  caveat on the headline result.
- **Definitions are CMA-like, not CMA's**: domain, connectivity and ridge
  definitions here are analogous to operational practice but not identical,
  so absolute values are not directly comparable to published CMA indices —
  the trends and seasonal cycle are the robust part.
- **Trend uncertainty**: 95% CIs and p-values are OLS, with
  Newey–West (lag 3) autocorrelation-robust p-values reported alongside
  (area 0.0008, west ridge 0.006, domain-mean Z 2.7×10⁻⁵ — no conclusion
  changes). Neither accounts for ERA5 observing-system changes over
  1979–2024, and the strong post-2014 run means the linear trend partly
  reflects a recent regime rather than a steady drift.
- ERA5 is a model–observation blend; this measures the high *within* the
  reanalysis, as with the companion studies.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib cartopy scipy cdsapi
# free CDS account + ~/.cdsapirc (see cdsapi docs), then:
python analysis.py   # downloads/caches the subset, redraws figures, writes data/stats.json
```

First run downloads 552 monthly-mean fields from the CDS
(`data/era5_z500_monthly_cds.nc`, ~48 MB). The cache is **not committed to
the repository** — only `data/stats.json` is.

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion studies: geostrophic balance, thermal wind, Ekman spiral, Arctic
amplification, and
[Arctic precipitation 1979–2024](https://github.com/linen9662-cyber/arctic-precipitation-era5).*

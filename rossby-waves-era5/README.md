# How fast do real Rossby waves actually move?

Textbook barotropic Rossby-wave theory gives the phase speed
*c = U − β/k²*: waves propagate westward relative to the mean flow, and
the longer the wave, the stronger the westward drift. This project
measures the actual phase speed of transient 500 hPa height waves in the
Northern Hemisphere midlatitude band (35–60°N) with a
wavenumber–frequency spectrum, one winter and one summer, and compares
it wavenumber by wavenumber with that formula.

## Data and method

- **Data**: ERA5 500 hPa geopotential (divided by g for height), daily
  12 UTC, DJF 2021/22 (90 days) and JJA 2022 (92 days), 21–69°N at
  1.5° resolution. The companion studies use the ARCO-ERA5 0.25° zarr,
  but there each chunk is a whole globe × 37 levels for a single hour,
  so a daily two-season series means ~180 very large downloads; this
  study uses the WeatherBench2 copy of ERA5 (ECMWF ERA5 conservatively
  regridded to 1.5°, public zarr, no account needed), whose archive
  ends in January 2023 — hence the last complete winter/summer pair.
  At 1.5° the synoptic waves studied here (zonal wavenumbers 3–10) are
  well resolved.
- **Band mean and anomaly**: heights are cos(lat)-weighted over
  35–60°N to give H(t, longitude). The transient anomaly removes the
  time mean at each longitude (the stationary wave) and the zonal mean
  at each time.
- **Spectrum**: 2-D FFT of the anomaly (Hann window and linear detrend
  in time; longitude is periodic). Positive frequency at positive
  wavenumber m is eastward propagation. For each m the reported phase
  speed is the power-weighted centroid frequency converted at the
  band-centre latitude 47.5°N, c = (f/m)·(2πa·cos φ)/86400; the
  spectral-peak speed is reported alongside as a cross-check.
- **Theory**: c = U − β/k² with β = 2Ωcos φ/a = 1.55×10⁻¹¹ m⁻¹s⁻¹ at
  φ = 47.5°N, k = m/(a cos φ), and U the seasonal zonal-mean
  geostrophic wind at 500 hPa averaged over the band, computed from
  the height field itself (U = 14.3 m/s in DJF, 8.5 m/s in JJA). This
  is the purely zonal barotropic formula — no meridional wavenumber,
  no deformation radius — exactly as taught, so its failures are
  informative.

## Key findings

**Synoptic waves do speed up eastward with wavenumber, as theory says.**
In winter the observed centroid phase speed rises from **+1.0 m/s at
m = 4 to +9.0 m/s at m = 7**; in summer from **−0.5 m/s at m = 4 to
+3.9 m/s at m = 8**. Short waves are carried east by the flow, long
waves are nearly stationary — the qualitative Rossby picture is right,
and every observed speed is well below U, i.e. all waves propagate
westward *relative to the mean flow*.

**For m = 5–8 in winter, the textbook formula is quantitatively good.**
Observed vs theory: m = 5, +3.3 vs +2.9 m/s; m = 6, +7.0 vs +6.4;
m = 7, +9.0 vs +8.5; m = 8, +8.9 vs +9.9. Agreement within ~1 m/s
across the synoptic range, with no tuning — U and β are measured, not
fitted.

**Long waves refuse to go west as fast as theory demands.** At m = 3
the observed speed is **−2.3 m/s in winter and −2.2 m/s in summer**,
where c = U − β/k² predicts **−17.5 and −23.3 m/s**. At m = 4 the
observed +1.0 / −0.5 m/s vs predicted −3.6 / −9.4 m/s. The missing
physics is exactly what the simple formula drops: a meridional
wavenumber l and the deformation radius replace β/k² by
β/(k² + l² + L_d⁻²), which caps the westward drift of long waves;
baroclinicity and stationary forcing further anchor them. Averaged
over m = 4–8 (variance-weighted), observed speeds are **+4.0 m/s
(winter) and +1.2 m/s (summer)** against theory's +1.8 and −3.5 m/s —
the bias is almost entirely the long-wave end.

**Winter waves are twice as large and about twice as fast.** Transient
RMS height anomaly is **102 m in DJF vs 52 m in JJA**, and the m = 4–8
weighted phase speed is 4.0 vs 1.2 m/s, tracking the stronger winter
flow (U = 14.3 vs 8.5 m/s) but by less than U itself changes. The
stationary wave shows the same contrast: RMS 105 m in winter
(dominant m = 3 — the familiar land–sea/terrain pattern) vs 25 m in
summer.

**Wavenumber 4 carries the most transient variance in both seasons**
(22% in DJF, 23% in JJA); m = 4–8 together hold 50% (DJF) and 60%
(JJA) of transient variance, m = 3–10 about three quarters. But the
spectrum at each m is broad (power-weighted spread ±4–7 m/s in phase
speed): there is no single clean dispersion ridge, especially in
summer, where the power maximum sits at low frequency for m = 4–7 —
slow, quasi-stationary summer patterns rather than textbook travelling
waves.

### Numbers at a glance (phase speed c, m/s, eastward positive)

| m | DJF share | DJF observed | DJF theory | JJA share | JJA observed | JJA theory |
| --- | --- | --- | --- | --- | --- | --- |
| 3 | 20% | −2.3 | −17.5 | 10% | −2.2 | −23.3 |
| 4 | 22% | +1.0 | −3.6 | 23% | −0.5 | −9.4 |
| 5 | 10% | +3.3 | +2.9 | 15% | +0.7 | −2.9 |
| 6 | 11% | +7.0 | +6.4 | 8% | +2.8 | +0.6 |
| 7 | 5% | +9.0 | +8.5 | 10% | +3.4 | +2.7 |
| 8 | 4% | +8.9 | +9.9 | 4% | +3.9 | +4.1 |
| m=4–8 weighted | 50% | +4.0 | +1.8 | 60% | +1.2 | −3.5 |

Observed = power-weighted centroid of the wavenumber–frequency
spectrum; U = 14.3 m/s (DJF), 8.5 m/s (JJA). Spectral-peak speeds and
full per-wavenumber statistics are in `data/stats.json`.

## Figures

![Hovmöller diagram](figures/fig1_hovmoller.png)

*Longitude–time diagram of the transient 500 hPa height anomaly
(35–60°N band mean). Ridges and troughs tilt eastward with time —
faster and twice as large in winter. Dashed line: 10 m/s eastward
reference slope at 47.5°N.*

![Wavenumber-frequency spectrum](figures/fig2_wavenumber_frequency_spectrum.png)

*Wavenumber–frequency power spectrum (log scale, normalised per
season) with the barotropic dispersion curve c = U − β/k² overlaid.
Winter power follows the curve for m ≥ 5; long-wave power piles up
near zero frequency, far from where the curve dives westward.*

![Phase speed vs theory](figures/fig3_phase_speed_vs_theory.png)

*Observed centroid phase speed by wavenumber (bars: spectral spread,
not a confidence interval; ×: spectral peak) against theory. The
curves agree at synoptic wavenumbers and diverge sharply at m = 3–4.*

## Limitations

- **One winter, one summer.** A single DJF/JJA pair (the last complete
  pair in the WeatherBench2 ERA5 archive) — interannual variability is
  not sampled, and the broad spectra mean individual-wavenumber
  centroids carry real uncertainty. The m = 4–8 aggregates and the
  long-wave discrepancy are the robust results; single-m values at
  m ≥ 9 are noisy.
- **Band averaging**: collapsing 35–60°N into one latitude circle
  projects out meridional structure — waves tilted in latitude or
  confined to part of the band are damped, and the effective
  propagation latitude varies with m. β, k and the speed conversion
  all use the single latitude 47.5°N.
- **Theory is the simplest version**: purely zonal, barotropic, no
  deformation radius, and U is a band-mean geostrophic wind rather
  than the steering-level flow each wave actually feels. The m = 3–4
  mismatch is interpreted against that baseline, not against a full
  baroclinic dispersion relation.
- **Centroid vs peak**: the power-weighted centroid is pulled toward
  zero frequency by the broad low-frequency power at each m; peak
  speeds (in `stats.json`, plotted as ×) are sometimes faster. Both
  are reported so the reader can judge.
- Daily 12 UTC sampling (Nyquist period 2 days) and 1.5° resolution
  are ample for m ≤ 10 synoptic waves but alias faster/smaller
  features into the spectrum's high-frequency tail.
- The cached subset (`data/era5_subset.nc`, `data/cache_months/`) is
  not kept in the repository; `analysis.py` re-downloads it.

## Reproduce

```
pip install numpy xarray netCDF4 matplotlib scipy "zarr<3" fsspec
python analysis.py   # downloads/caches the subset, redraws figures, writes data/stats.json
```

*Part of a dynamic-meteorology knowledge framework + data-validation series.
Companion studies: geostrophic balance, thermal wind, Ekman spiral,
Arctic amplification.*

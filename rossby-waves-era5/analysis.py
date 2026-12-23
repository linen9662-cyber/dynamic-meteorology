#!/usr/bin/env python3
"""
How fast do real Rossby waves actually move?

Measures the phase speed of transient 500 hPa height waves in the Northern
Hemisphere midlatitude band (35-60N) from ERA5, using a longitude-time
(Hovmoeller) diagram and a wavenumber-frequency (2-D FFT) spectrum, for
one winter (DJF 2021/22) and one summer (JJA 2022).  Observed phase speeds by zonal wavenumber are
compared with the textbook barotropic Rossby-wave dispersion relation

    c = U - beta / k^2 ,

with beta evaluated at the band-centre latitude (47.5N), k converted from
zonal wavenumber m via k = m / (a cos(phi)), and U the observed seasonal
zonal-mean geostrophic wind at 500 hPa averaged over the band (computed
from the height field itself, so only geopotential has to be downloaded).

Sampling: daily at 12 UTC, 1.5 degree grid, 21-69N.  Data source note:
the companion studies use the ARCO-ERA5 0.25-degree zarr, but there each
chunk is a whole globe x 37 levels for one hour, so a daily two-season
time series means ~180 very large chunk downloads.  This study instead
uses the WeatherBench2 copy of ERA5 (ECMWF ERA5 conservatively regridded
to 1.5 degrees, 6-hourly, public zarr, no account needed), whose chunks
span 2 days; that archive ends in January 2023, hence DJF 2021/22 +
JJA 2022, the last complete winter/summer pair.  At 1.5 degrees the
synoptic waves studied here (zonal wavenumbers 3-10) are well resolved.

Outputs: cached subset (data/era5_subset.nc, not kept in the repository),
three figures in figures/, statistics in data/stats.json.

Usage:  python analysis.py
Requires: numpy, xarray, netCDF4, matplotlib, scipy, zarr (v2), fsspec.
Note: behind an HTTP proxy, fsspec/aiohttp needs trust_env=True (set below);
it is harmless without a proxy.
"""

import datetime
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
CACHE = os.path.join(DATA_DIR, "era5_subset.nc")
DAY_CACHE = os.path.join(DATA_DIR, "cache_months")  # per-month downloads, resumable

ERA5_URL = ("https://storage.googleapis.com/weatherbench2/datasets/era5/"
            "1959-2023_01_10-6h-240x121_equiangular_with_poles_"
            "conservative.zarr")
LEVEL = 500                       # hPa
G = 9.80665                       # m s-2
OMEGA = 7.2921159e-5              # rad s-1
A_EARTH = 6.371e6                 # m
BAND = (35.0, 60.0)               # analysis latitude band, degrees N
PHI_C = 47.5                      # band-centre latitude for beta and k
DT_DAYS = 1.0                     # sampling interval

SEASONS = {
    "DJF": (datetime.date(2021, 12, 1), datetime.date(2022, 2, 28)),
    "JJA": (datetime.date(2022, 6, 1), datetime.date(2022, 8, 31)),
}
COLORS = {"DJF": "#c2512c", "JJA": "#0e6e6e"}

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.titlesize": 11, "axes.labelsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9,
})


def season_dates():
    out = {}
    for name, (start, end) in SEASONS.items():
        days, d = [], start
        while d <= end:
            days.append(d)
            d += datetime.timedelta(days=int(DT_DAYS))
        out[name] = days
    return out


def download_subset():
    """Fetch 500 hPa geopotential for the sampled days; cache as netCDF.

    Downloads one calendar month at a time (each zarr chunk spans 2 days
    x 13 levels x the globe at 1.5 degrees) and caches each month as an
    .npy file so an interrupted download can resume.
    """
    if os.path.exists(CACHE):
        print(f"Using cached subset {CACHE}")
        return xr.open_dataset(CACHE)

    import fsspec
    import zarr

    os.makedirs(DAY_CACHE, exist_ok=True)
    print("Opening WeatherBench2 ERA5 zarr store ...")
    mapper = fsspec.get_mapper(ERA5_URL, client_kwargs={"trust_env": True})
    root = zarr.open_group(mapper, mode="r")
    levels = root["level"][:]
    level_idx = int(np.where(levels == LEVEL)[0][0])
    lat_all = root["latitude"][:].astype(np.float64)   # -90 .. 90, 1.5 deg
    lon = root["longitude"][:].astype(np.float64)      # 0 .. 358.5
    rows = np.where((lat_all >= 20) & (lat_all <= 70))[0]
    lat = lat_all[rows]
    epoch = datetime.datetime(1959, 1, 1)  # time: hours since 1959-01-01, 6-hourly

    def time_index(dt):
        return int((dt - epoch).total_seconds() // (6 * 3600))

    dates_by_season = season_dates()
    all_dates = [d for days in dates_by_season.values() for d in days]
    fields = []
    months = sorted({(d.year, d.month) for d in all_dates})
    for year, month in months:
        month_file = os.path.join(DAY_CACHE, f"z500_{year}{month:02d}.npy")
        month_dates = [d for d in all_dates
                       if d.year == year and d.month == month]
        if os.path.exists(month_file):
            block = np.load(month_file)
            print(f"  {year}-{month:02d} (cached month)")
        else:
            t0 = time_index(datetime.datetime(year, month, 1, 12))
            t1 = time_index(datetime.datetime(
                month_dates[-1].year, month_dates[-1].month,
                month_dates[-1].day, 12)) + 1
            # Array layout is (time, level, longitude, latitude); daily
            # 12 UTC is every 4th 6-hourly step.
            block = root["geopotential"][t0:t1:4, level_idx, :,
                                         rows[0]:rows[-1] + 1]
            block = np.transpose(block, (0, 2, 1)).astype(np.float32)
            np.save(month_file, block)
            print(f"  fetched {year}-{month:02d} ({block.shape[0]} days)")
        assert block.shape[0] == len(month_dates), (year, month, block.shape)
        fields.append(block)

    times = [datetime.datetime(d.year, d.month, d.day, 12) for d in all_dates]
    ds = xr.Dataset(
        {"z": (("time", "latitude", "longitude"), np.concatenate(fields))},
        coords={"time": np.array(times, dtype="datetime64[ns]"),
                "latitude": lat, "longitude": lon},
        attrs={"source": "ERA5 via WeatherBench2 (ECMWF ERA5, conservatively "
                         "regridded to 1.5 deg, public zarr)",
               "sampling": "500 hPa geopotential, daily 12 UTC, "
                           "DJF 2021/22 + JJA 2022, 21-69N, 1.5 deg"},
    )
    ds["z"].attrs["units"] = "m2 s-2"
    os.makedirs(DATA_DIR, exist_ok=True)
    ds.to_netcdf(CACHE)
    print(f"Cached subset -> {CACHE}")
    return ds


# ----------------------------------------------------------------------
# Diagnostics
# ----------------------------------------------------------------------

def band_mean_height(ds):
    """Cos(lat)-weighted 35-60N mean height H(t, lon), per season."""
    lat = ds["latitude"].values
    rows = (lat >= BAND[0]) & (lat <= BAND[1])
    w = np.cos(np.deg2rad(lat[rows]))
    w = w / w.sum()
    height = ds["z"].values.astype(np.float64) / G        # (t, lat, lon), m
    h_band = np.tensordot(height[:, rows, :], w, axes=([1], [0]))
    months = ds["time"].dt.month.values
    years = ds["time"].dt.year.values
    sel = {"DJF": np.isin(months, [12, 1, 2]),
           "JJA": np.isin(months, [6, 7, 8])}
    dates = ds["time"].values
    return {s: (dates[sel[s]], h_band[sel[s]]) for s in SEASONS}, height, rows


def zonal_mean_geostrophic_u(ds, height):
    """Seasonal zonal-mean geostrophic u at 500 hPa, band-averaged.

    ug(phi) = -(g/f) dZbar/dy from the time- and zonal-mean height profile;
    then cos(lat)-weighted over 35-60N.  Using the geostrophic wind from
    the height field avoids downloading the u-wind chunks as well; at
    500 hPa in midlatitudes the zonal-mean ageostrophic part is small.
    """
    lat = ds["latitude"].values
    months = ds["time"].dt.month.values
    phi = np.deg2rad(lat)
    f = 2 * OMEGA * np.sin(phi)
    rows = (lat >= BAND[0]) & (lat <= BAND[1])
    w = np.cos(phi[rows]); w = w / w.sum()
    out, profiles = {}, {}
    for season, msel in [("DJF", np.isin(months, [12, 1, 2])),
                         ("JJA", np.isin(months, [6, 7, 8]))]:
        zbar = height[msel].mean(axis=(0, 2))            # (lat,)
        dz_dy = np.gradient(zbar, phi * A_EARTH)         # lat axis N->S handled
        ug = -(G / f) * dz_dy                            # gradient uses signed phi
        out[season] = float(np.sum(w * ug[rows]))
        profiles[season] = (lat.copy(), ug)
    return out, profiles


def transient_anomaly(h_band):
    """Remove stationary wave (time mean per longitude) and zonal mean."""
    anom = h_band - h_band.mean(axis=0, keepdims=True)
    anom = anom - anom.mean(axis=1, keepdims=True)
    return anom


def wavenumber_frequency_spectrum(anom):
    """2-D FFT power P(m, freq) of the transient anomaly.

    Returns wavenumbers m = 0..30, frequencies in cycles/day signed so
    that POSITIVE frequency at positive m means EASTWARD propagation
    (phase speed c = freq/m * latitude-circle circumference), and power.
    A Hann window in time and linear detrending limit spectral leakage;
    longitude is periodic so no window is needed there.
    """
    nt, nlon = anom.shape
    t = np.arange(nt)
    # Linear detrend per longitude.
    slope = np.polyfit(t, anom, 1)[0]
    detr = anom - np.outer(t - t.mean(), slope)
    window = np.hanning(nt)[:, None]
    spec = np.fft.fft2(detr * window)                    # axes (time, lon)
    power = np.abs(spec) ** 2
    # np.fft frequency for axis 0: a wave cos(2pi(m lon/360 - f t)) with
    # f > 0 (eastward) appears at FFT time-frequency -f, lon wavenumber +m.
    fft_freq = np.fft.fftfreq(nt, d=DT_DAYS)             # cycles/day
    freq_east = -fft_freq                                # eastward positive
    order = np.argsort(freq_east)
    power = power[order, :]
    freq_east = freq_east[order]
    m_max = 30
    return np.arange(m_max + 1), freq_east, power[:, :m_max + 1]


def phase_speed(freq_cpd, m):
    """Phase speed (m/s) at PHI_C for frequency (cycles/day), wavenumber m."""
    circumference = 2 * np.pi * A_EARTH * np.cos(np.deg2rad(PHI_C))
    return freq_cpd / m * circumference / 86400.0


def theory_phase_speed(m, u_mean):
    """c = U - beta/k^2 at PHI_C, k = m/(a cos phi)."""
    phi = np.deg2rad(PHI_C)
    beta = 2 * OMEGA * np.cos(phi) / A_EARTH
    k = m / (A_EARTH * np.cos(phi))
    return u_mean - beta / k ** 2


def spectrum_stats(m_vals, freq, power, u_mean):
    """Per-wavenumber variance share and phase-speed estimates."""
    # Transient variance by wavenumber: sum over nonzero frequencies.
    nz = np.abs(freq) > 1e-9
    var_by_m = power[nz, :].sum(axis=0)
    total = var_by_m[1:].sum()
    stats = {}
    for m in range(1, 16):
        p = power[:, m]
        p_nz = np.where(nz, p, 0.0)
        # Power-weighted centroid frequency and spread (nonzero freq only).
        wsum = p_nz.sum()
        f_cent = float(np.sum(p_nz * freq) / wsum)
        f_std = float(np.sqrt(np.sum(p_nz * (freq - f_cent) ** 2) / wsum))
        f_peak = float(freq[np.argmax(p_nz)])
        stats[m] = {
            "variance_share_pct": float(100 * var_by_m[m] / total),
            "centroid_freq_cpd": f_cent,
            "centroid_phase_speed_ms": float(phase_speed(f_cent, m)),
            "centroid_spread_ms": float(phase_speed(f_std, m)),
            "peak_freq_cpd": f_peak,
            "peak_phase_speed_ms": float(phase_speed(f_peak, m)),
            "peak_period_days": (float(1 / abs(f_peak)) if f_peak != 0 else None),
            "theory_phase_speed_ms": float(theory_phase_speed(m, u_mean)),
        }
    # Variance-weighted mean phase speed over the synoptic range m = 4..8.
    ms = list(range(4, 9))
    wts = np.array([var_by_m[m] for m in ms])
    obs = np.array([stats[m]["centroid_phase_speed_ms"] for m in ms])
    thy = np.array([stats[m]["theory_phase_speed_ms"] for m in ms])
    summary = {
        "dominant_wavenumber": int(1 + np.argmax(var_by_m[1:16])),
        "variance_share_m4_8_pct": float(100 * wts.sum() / total),
        "variance_share_m3_10_pct": float(
            100 * var_by_m[3:11].sum() / total),
        "weighted_phase_speed_m4_8_ms": float(np.sum(wts * obs) / wts.sum()),
        "weighted_theory_m4_8_ms": float(np.sum(wts * thy) / wts.sum()),
    }
    return stats, summary


# ----------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------

def fig1_hovmoller(season_data, anomalies, stats):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.6), sharey=False)
    lon = np.arange(0, 360, 1.5)
    for ax, season in zip(axes, ["DJF", "JJA"]):
        dates, _ = season_data[season]
        anom = anomalies[season]
        smooth = gaussian_filter(anom, sigma=(0.7, 2.0), mode=("nearest", "wrap"))
        days = np.arange(len(dates)) * DT_DAYS
        mesh = ax.pcolormesh(lon, days, np.clip(smooth, -150, 150),
                             cmap="RdBu_r", vmin=-150, vmax=150,
                             shading="auto")
        ax.contour(lon, days, smooth, levels=[0], colors="0.25",
                   linewidths=0.6)
        # Reference slope: a feature moving east at 10 m/s at 47.5N.
        deg_per_day = phase_speed(1.0, 1)  # placeholder, replaced below
        circ = 2 * np.pi * A_EARTH * np.cos(np.deg2rad(PHI_C))
        deg_per_day = 10.0 * 86400 / circ * 360
        x0, y0 = 30, 8
        ax.plot([x0, x0 + deg_per_day * 20], [y0, y0 + 20], color="k",
                lw=1.6, ls="--")
        ax.annotate("10 m/s eastward", xy=(x0 + deg_per_day * 20, y0 + 20),
                    xytext=(6, 2), textcoords="offset points", fontsize=8.5)
        ax.set_xlim(0, 360)
        ax.set_ylim(days[-1], 0)
        ax.set_xticks(range(0, 361, 60))
        ax.set_xlabel("Longitude (°E)")
        label = ("DJF 2021/22" if season == "DJF" else "JJA 2022")
        rms = float(np.sqrt(np.mean(anom ** 2)))
        ax.set_title(f"({chr(97 + list(SEASONS).index(season))}) {label}"
                     f"  —  transient RMS {rms:.0f} m",
                     loc="left", fontweight="bold")
    axes[0].set_ylabel("Days since 1 Dec 2021 / 1 Jun 2022")
    fig.suptitle("Hovmöller diagram: 500 hPa height anomaly, 35–60°N band mean\n"
                 "(stationary wave and zonal mean removed; red = ridge, "
                 "blue = trough; capped at ±150 m)",
                 fontsize=12, fontweight="bold")
    cax = fig.add_axes([0.925, 0.18, 0.014, 0.64])
    cb = fig.colorbar(mesh, cax=cax)
    cb.set_label("Height anomaly (m)")
    fig.tight_layout(rect=[0, 0, 0.91, 0.92])
    fig.savefig(os.path.join(FIG_DIR, "fig1_hovmoller.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)


def fig2_spectrum(spectra, u_means):
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.4), sharey=True)
    mesh = None
    for ax, season in zip(axes, ["DJF", "JJA"]):
        m_vals, freq, power = spectra[season]
        sel_m = (m_vals >= 1) & (m_vals <= 12)
        sel_f = (freq >= -0.26) & (freq <= 0.26)
        p = power[np.ix_(sel_f, sel_m)]
        p_norm = p / p.max()
        # Light smoothing for display only; statistics use the raw spectrum.
        p_disp = gaussian_filter(np.log10(p_norm + 1e-4), sigma=0.7)
        mesh = ax.pcolormesh(m_vals[sel_m], freq[sel_f], p_disp,
                             cmap="YlOrRd", vmin=-3, vmax=0, shading="auto")
        # Theory dispersion curve f(m) from c = U - beta/k^2.
        mm = np.linspace(1, 12, 200)
        c_th = theory_phase_speed(mm, u_means[season])
        circ = 2 * np.pi * A_EARTH * np.cos(np.deg2rad(PHI_C))
        f_th = mm * c_th * 86400 / circ
        ax.plot(mm, f_th, color="#123a6d", lw=2.2,
                label=f"Theory $c=U-\\beta/k^2$, U={u_means[season]:.1f} m/s")
        ax.axhline(0, color="0.35", lw=0.9)
        ax.text(11.7, 0.012, "eastward propagation", ha="right", fontsize=8.5,
                color="0.25")
        ax.text(11.7, -0.032, "westward propagation", ha="right", fontsize=8.5,
                color="0.25")
        ax.set_xlim(1, 12)
        ax.set_ylim(-0.26, 0.26)
        ax.set_xticks(range(1, 13))
        ax.set_xlabel("Zonal wavenumber m")
        label = "DJF 2021/22" if season == "DJF" else "JJA 2022"
        ax.set_title(f"({'a' if season == 'DJF' else 'b'}) {label}",
                     loc="left", fontweight="bold")
        ax.legend(frameon=False, fontsize=8.5, loc="upper left")
        ax.grid(alpha=0.2)
    axes[0].set_ylabel("Frequency (cycles/day, eastward positive)")
    fig.suptitle("Wavenumber–frequency spectrum of transient 500 hPa height, "
                 "35–60°N\n(log$_{10}$ power, normalised per season; "
                 "blue = barotropic Rossby dispersion)",
                 fontsize=12, fontweight="bold")
    cax = fig.add_axes([0.925, 0.18, 0.014, 0.64])
    cb = fig.colorbar(mesh, cax=cax, ticks=[-3, -2, -1, 0])
    cb.set_label("log$_{10}$(power / max)")
    fig.tight_layout(rect=[0, 0, 0.91, 0.92])
    fig.savefig(os.path.join(FIG_DIR, "fig2_wavenumber_frequency_spectrum.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)


def fig3_phase_speeds(all_stats, u_means):
    fig, ax = plt.subplots(figsize=(10.5, 5.6))
    ms = np.arange(3, 11)
    for season in ["DJF", "JJA"]:
        obs = np.array([all_stats[season][m]["centroid_phase_speed_ms"]
                        for m in ms])
        spread = np.array([all_stats[season][m]["centroid_spread_ms"]
                           for m in ms])
        peak = np.array([all_stats[season][m]["peak_phase_speed_ms"]
                         for m in ms])
        color = COLORS[season]
        label = "DJF 2021/22" if season == "DJF" else "JJA 2022"
        ax.errorbar(ms, obs, yerr=spread, color=color, lw=1.0, alpha=0.55,
                    capsize=3, fmt="none")
        ax.plot(ms, obs, "-o", color=color, lw=2.4, ms=6,
                label=f"{label} observed centroid (bars: spectral spread)")
        ax.plot(ms, peak, "x", color=color, ms=8, mew=1.8,
                label=f"{label} spectral peak")
        mm = np.linspace(3, 10, 100)
        ax.plot(mm, theory_phase_speed(mm, u_means[season]), "--",
                color=color, lw=1.6, alpha=0.85,
                label=f"{label} theory $U-\\beta/k^2$ (U={u_means[season]:.1f} m/s)")
        ax.axhline(u_means[season], color=color, lw=0.9, ls=":", alpha=0.7)
    ax.axhline(0, color="0.35", lw=0.9)
    ax.set_xlabel("Zonal wavenumber m")
    ax.set_ylabel("Phase speed c (m/s, eastward positive)")
    ax.set_title("Observed vs theoretical Rossby-wave phase speed, 500 hPa, "
                 "35–60°N\n(dotted: seasonal zonal-mean wind U — waves "
                 "propagate westward relative to it)",
                 loc="left", fontweight="bold", fontsize=11.5)
    ax.set_xticks(ms)
    ax.grid(alpha=0.25)
    ax.legend(frameon=True, framealpha=0.9, fontsize=8.8, ncol=2, loc="upper left")
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_phase_speed_vs_theory.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)


# ----------------------------------------------------------------------

def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    ds = download_subset()
    season_data, height, _ = band_mean_height(ds)
    u_means, u_profiles = zonal_mean_geostrophic_u(ds, height)

    anomalies, spectra, all_stats, summaries = {}, {}, {}, {}
    extra = {}
    for season in SEASONS:
        _, h_band = season_data[season]
        anom = transient_anomaly(h_band)
        anomalies[season] = anom
        m_vals, freq, power = wavenumber_frequency_spectrum(anom)
        spectra[season] = (m_vals, freq, power)
        stats, summary = spectrum_stats(m_vals, freq, power, u_means[season])
        all_stats[season] = stats
        summaries[season] = summary
        # Stationary wave: time-mean zonal anomaly of the band mean.
        stationary = h_band.mean(axis=0) - h_band.mean()
        stat_spec = np.abs(np.fft.rfft(stationary)) ** 2
        extra[season] = {
            "n_times": int(h_band.shape[0]),
            "transient_rms_m": float(np.sqrt(np.mean(anom ** 2))),
            "stationary_rms_m": float(np.sqrt(np.mean(stationary ** 2))),
            "stationary_dominant_wavenumber":
                int(1 + np.argmax(stat_spec[1:16])),
            "u_mean_geostrophic_ms": u_means[season],
        }

    fig1_hovmoller(season_data, anomalies, all_stats)
    fig2_spectrum(spectra, u_means)
    fig3_phase_speeds(all_stats, u_means)
    print("Figures written to", FIG_DIR)

    beta = 2 * OMEGA * np.cos(np.deg2rad(PHI_C)) / A_EARTH
    out = {
        "sampling": "ERA5 (WeatherBench2 1.5deg regrid) 500 hPa geopotential, "
                    "daily 12 UTC, DJF 2021-12-01..2022-02-28 + "
                    "JJA 2022-06-01..2022-08-31, band mean 35-60N "
                    "(cos-lat weighted); transient "
                    "anomaly = minus time mean (stationary wave) and zonal mean",
        "phi_centre_deg": PHI_C,
        "beta_per_m_s": float(beta),
        "seasons": {},
    }
    for season in SEASONS:
        out["seasons"][season] = {
            **extra[season],
            **summaries[season],
            "by_wavenumber": {str(m): all_stats[season][m]
                              for m in range(1, 16)},
        }
        s = summaries[season]
        print(f"\n=== {season}: U={u_means[season]:.1f} m/s, "
              f"transient RMS={extra[season]['transient_rms_m']:.0f} m, "
              f"stationary RMS={extra[season]['stationary_rms_m']:.0f} m "
              f"(m={extra[season]['stationary_dominant_wavenumber']}) ===")
        print(f"dominant m={s['dominant_wavenumber']}, "
              f"m4-8 share={s['variance_share_m4_8_pct']:.0f}%, "
              f"weighted c obs={s['weighted_phase_speed_m4_8_ms']:.1f} vs "
              f"theory={s['weighted_theory_m4_8_ms']:.1f} m/s")
        for m in range(3, 11):
            st = all_stats[season][m]
            print(f"  m={m:2d} share={st['variance_share_pct']:5.1f}%  "
                  f"c_centroid={st['centroid_phase_speed_ms']:+6.1f} "
                  f"(+/-{st['centroid_spread_ms']:.1f})  "
                  f"c_peak={st['peak_phase_speed_ms']:+6.1f}  "
                  f"c_theory={st['theory_phase_speed_ms']:+6.1f} m/s")

    with open(os.path.join(DATA_DIR, "stats.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print("\nStats saved to data/stats.json")


if __name__ == "__main__":
    main()

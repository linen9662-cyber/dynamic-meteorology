#!/usr/bin/env python3
"""
How geostrophic is the real atmosphere?

Computes the ageostrophic wind Va = V - Vg from ERA5 (ARCO-ERA5 public zarr,
no account needed) for 12 sample times in 2024 (15th of each month, 12 UTC),
at 850 and 500 hPa, on a ~1 degree grid (every 4th 0.25-degree point).

Outputs: cached subset (data/era5_subset.nc), three figures in figures/,
and key statistics printed to stdout and saved to data/stats.json.

Usage:  python analysis.py
Requires: numpy, xarray, netCDF4, matplotlib, zarr (v2), fsspec.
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

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
CACHE = os.path.join(DATA_DIR, "era5_subset.nc")

ARCO_URL = ("https://storage.googleapis.com/gcp-public-data-arco-era5/"
            "ar/full_37-1h-0p25deg-chunk-1.zarr-v3")
LEVELS = [850, 500]                      # hPa
TIMES = [datetime.datetime(2024, m, 15, 12) for m in range(1, 13)]
STRIDE = 4                               # 0.25 deg -> ~1 deg
G = 9.80665                              # m s-2
OMEGA = 7.2921e-5                        # rad s-1
A_EARTH = 6.371e6                        # m
MIN_WIND = 2.0                           # m/s; ratio/angle stats need |V| >= this


def download_subset():
    """Fetch the sampled subset from ARCO-ERA5 and cache it as netCDF."""
    if os.path.exists(CACHE):
        print(f"Using cached subset {CACHE}")
        return xr.open_dataset(CACHE)

    import fsspec
    import zarr

    print("Opening ARCO-ERA5 zarr store ...")
    mapper = fsspec.get_mapper(ARCO_URL, client_kwargs={"trust_env": True})
    root = zarr.open_group(mapper, mode="r")

    levels = root["level"][:]
    level_idx = [int(np.where(levels == lev)[0][0]) for lev in LEVELS]
    lat = root["latitude"][::STRIDE].astype(np.float64)
    lon = root["longitude"][::STRIDE].astype(np.float64)
    epoch = datetime.datetime(1900, 1, 1)  # time units: hours since 1900-01-01

    varmap = {"u": "u_component_of_wind",
              "v": "v_component_of_wind",
              "z": "geopotential"}
    data = {k: [] for k in varmap}
    for t in TIMES:
        tidx = int((t - epoch).total_seconds() // 3600)
        for short, full in varmap.items():
            # One chunk download per (time, variable); keep both levels.
            chunk = root[full][tidx, :, ::STRIDE, ::STRIDE]
            data[short].append(chunk[level_idx].astype(np.float32))
        print(f"  fetched {t:%Y-%m-%d %H} UTC")

    ds = xr.Dataset(
        {k: (("time", "level", "latitude", "longitude"),
             np.stack(v)) for k, v in data.items()},
        coords={"time": np.array(TIMES, dtype="datetime64[ns]"),
                "level": LEVELS, "latitude": lat, "longitude": lon},
        attrs={"source": "ARCO-ERA5 (ECMWF ERA5 via Google Cloud public data)",
               "sampling": "2024, 15th of each month 12 UTC, 850/500 hPa, ~1 deg"},
    )
    ds["u"].attrs["units"] = "m s-1"
    ds["v"].attrs["units"] = "m s-1"
    ds["z"].attrs["units"] = "m2 s-2"
    os.makedirs(DATA_DIR, exist_ok=True)
    ds.to_netcdf(CACHE)
    print(f"Cached subset -> {CACHE}")
    return ds


def geostrophic_wind(ds):
    """Return dataset with ug, vg, ageostrophic fraction and turning angle."""
    lat = ds["latitude"].values
    lon = ds["longitude"].values
    phi = np.deg2rad(lat)
    f = 2 * OMEGA * np.sin(phi)                       # (lat,)
    height = ds["z"].values / G                       # geopotential height, m

    dphi = np.deg2rad(np.gradient(lat))               # signed spacing, rad
    dlam = np.deg2rad(np.gradient(lon))
    # Spherical gradients, centred differences (np.gradient), periodic in lon
    # handled by padding the longitude axis before differentiating.
    hp = np.concatenate([height[..., -1:], height, height[..., :1]], axis=-1)
    dz_dlam = np.gradient(hp, axis=-1)[..., 1:-1] / dlam
    dz_dphi = np.gradient(height, axis=-2) / dphi[None, None, :, None]

    with np.errstate(divide="ignore", invalid="ignore"):
        ug = -(G / (A_EARTH * f))[None, None, :, None] * dz_dphi
        vg = (G / (A_EARTH * np.cos(phi) * f))[None, None, :, None] * dz_dlam

    u, v = ds["u"].values, ds["v"].values
    ua, va = u - ug, v - vg                           # ageostrophic wind
    speed = np.hypot(u, v)
    speed_g = np.hypot(ug, vg)
    speed_a = np.hypot(ua, va)
    frac = speed_a / speed                            # non-geostrophic fraction
    cosang = (u * ug + v * vg) / (speed * speed_g)
    angle = np.rad2deg(np.arccos(np.clip(cosang, -1, 1)))

    # Mask: |lat| < 5 deg (f -> 0, geostrophy meaningless) and calm points
    # for the ratio/angle diagnostics.
    lat_mask = np.abs(lat) < 5
    frac[:, :, lat_mask, :] = np.nan
    angle[:, :, lat_mask, :] = np.nan
    speed_a[:, :, lat_mask, :] = np.nan
    calm = speed < MIN_WIND
    frac[calm] = np.nan
    angle[calm] = np.nan

    out = ds.copy()
    for name, arr in [("ug", ug), ("vg", vg), ("speed", speed),
                      ("speed_a", speed_a), ("frac", frac), ("angle", angle)]:
        out[name] = (("time", "level", "latitude", "longitude"),
                     arr.astype(np.float32))
    return out


BANDS = [("Tropics 5-20", 5, 20), ("Subtropics 20-35", 20, 35),
         ("Midlatitudes 35-60", 35, 60), ("High latitudes 60-85", 60, 85)]


def band_stats(ds):
    """Median/IQR of fraction and angle by latitude band, hemisphere, level."""
    lat = ds["latitude"].values
    stats = {}
    for hemi, sign in [("NH", 1), ("SH", -1)]:
        for name, lo, hi in BANDS:
            rows = (sign * lat >= lo) & (sign * lat < hi)
            for li, lev in enumerate(LEVELS):
                fr = ds["frac"].values[:, li][:, rows, :].ravel()
                an = ds["angle"].values[:, li][:, rows, :].ravel()
                sa = ds["speed_a"].values[:, li][:, rows, :].ravel()
                fr, an, sa = [x[np.isfinite(x)] for x in (fr, an, sa)]
                stats[f"{hemi} {name} {lev}hPa"] = {
                    "frac_median": float(np.median(fr)),
                    "frac_q25": float(np.percentile(fr, 25)),
                    "frac_q75": float(np.percentile(fr, 75)),
                    "angle_median_deg": float(np.median(an)),
                    "speed_a_median": float(np.median(sa)),
                    "n": int(fr.size),
                }
    return stats


def seasonal_stats(ds):
    """DJF vs JJA midlatitude (35-60, both hemispheres) fraction medians."""
    months = ds["time"].dt.month.values
    lat = np.abs(ds["latitude"].values)
    rows = (lat >= 35) & (lat < 60)
    out = {}
    for season, sel in [("DJF", np.isin(months, [12, 1, 2])),
                        ("JJA", np.isin(months, [6, 7, 8]))]:
        for li, lev in enumerate(LEVELS):
            fr = ds["frac"].values[sel, li][:, rows, :].ravel()
            fr = fr[np.isfinite(fr)]
            out[f"{season} midlat {lev}hPa"] = float(np.median(fr))
    return out


def make_figures(ds, stats):
    os.makedirs(FIG_DIR, exist_ok=True)
    lat, lon = ds["latitude"].values, ds["longitude"].values
    lon_plot = np.where(lon > 180, lon - 360, lon)
    order = np.argsort(lon_plot)

    # --- Fig 1: maps of annual-median ageostrophic fraction -------------
    fig, axes = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True)
    for ax, li, lev in zip(axes, range(2), LEVELS):
        med = np.nanmedian(ds["frac"].values[:, li], axis=0)
        pcm = ax.pcolormesh(lon_plot[order], lat, med[:, order],
                            cmap="YlOrRd", vmin=0, vmax=0.8, shading="auto")
        ax.axhspan(-5, 5, color="0.85", hatch="///", edgecolor="0.6", lw=0)
        ax.set_ylabel("Latitude")
        ax.set_title(f"{lev} hPa", loc="left", fontsize=11)
        ax.set_ylim(-85, 85)
    axes[1].set_xlabel("Longitude")
    fig.suptitle("Ageostrophic fraction |Va|/|V| — median of 12 sample times, 2024\n"
                 "(hatched: |lat| < 5°, geostrophy not defined; no coastlines)",
                 fontsize=12)
    fig.colorbar(pcm, ax=axes, shrink=0.85, label="|Va| / |V|")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig1_ageostrophic_fraction_map.png"), dpi=200)
    plt.close(fig)

    # --- Fig 2: zonal-median profile by level and season ----------------
    months = ds["time"].dt.month.values
    fig, ax = plt.subplots(figsize=(9, 5.2))
    for li, lev in enumerate(LEVELS):
        for season, sel, style in [("DJF", np.isin(months, [12, 1, 2]), "-"),
                                   ("JJA", np.isin(months, [6, 7, 8]), "--")]:
            prof = np.nanmedian(ds["frac"].values[sel, li], axis=(0, 2))
            ax.plot(lat, prof, style, lw=1.8,
                    label=f"{lev} hPa, {season}")
    ax.axvspan(-5, 5, color="0.9")
    ax.set_xlabel("Latitude (degrees)")
    ax.set_ylabel("Median |Va| / |V|")
    ax.set_title("Ageostrophic fraction vs latitude (zonal median, 2024 samples)")
    ax.set_xlim(-85, 85)
    ax.set_ylim(0, 1.05)  # tropical values exceed 1 near the mask edge
    ax.grid(alpha=0.3)
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_zonal_profile.png"), dpi=200)
    plt.close(fig)

    # --- Fig 3: latitude-band medians with IQR --------------------------
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.8), sharey=True)
    x = np.arange(len(BANDS))
    for ax, hemi in zip(axes, ["NH", "SH"]):
        for j, lev in enumerate(LEVELS):
            med = [stats[f"{hemi} {name} {lev}hPa"]["frac_median"]
                   for name, _, _ in BANDS]
            lo = [stats[f"{hemi} {name} {lev}hPa"]["frac_median"]
                  - stats[f"{hemi} {name} {lev}hPa"]["frac_q25"]
                  for name, _, _ in BANDS]
            hi = [stats[f"{hemi} {name} {lev}hPa"]["frac_q75"]
                  - stats[f"{hemi} {name} {lev}hPa"]["frac_median"]
                  for name, _, _ in BANDS]
            ax.bar(x + (j - 0.5) * 0.38, med, width=0.38,
                   yerr=[lo, hi], capsize=3, label=f"{lev} hPa",
                   color="#4c78a8" if lev == 850 else "#f58518", alpha=0.9)
        ax.set_xticks(x)
        ax.set_xticklabels([b[0].replace(" ", "\n", 1) for b in BANDS],
                           fontsize=8.5)
        ax.set_title("Northern Hemisphere" if hemi == "NH"
                     else "Southern Hemisphere")
        ax.grid(axis="y", alpha=0.3)
    axes[0].set_ylabel("Median |Va| / |V|  (whiskers: IQR)")
    axes[0].legend(frameon=False)
    fig.suptitle("Ageostrophic fraction by latitude band (12 sample times, 2024)")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_latitude_bands.png"), dpi=200)
    plt.close(fig)
    print("Figures written to", FIG_DIR)


def main():
    ds = geostrophic_wind(download_subset())
    stats = band_stats(ds)
    seasonal = seasonal_stats(ds)
    make_figures(ds, stats)

    print("\n=== Ageostrophic fraction |Va|/|V| (median [IQR]), angle, |Va| ===")
    for key, s in stats.items():
        print(f"{key:32s} frac={s['frac_median']:.3f} "
              f"[{s['frac_q25']:.3f}-{s['frac_q75']:.3f}]  "
              f"angle={s['angle_median_deg']:.1f} deg  "
              f"|Va|={s['speed_a_median']:.2f} m/s  n={s['n']}")
    print("\n=== Seasonal, midlatitudes 35-60 (both hemispheres) ===")
    for key, val in seasonal.items():
        print(f"{key:32s} frac median={val:.3f}")

    # Hotspots: grid points with largest annual-median fraction at 500 hPa,
    # midlatitudes only, to name the usual suspects from the data itself.
    lat, lon = ds["latitude"].values, ds["longitude"].values
    med500 = np.nanmedian(ds["frac"].values[:, 1], axis=0)
    rows = (np.abs(lat) >= 20) & (np.abs(lat) < 70)
    sub = np.where(rows[:, None] & np.isfinite(med500), med500, -np.inf)
    flat = np.argsort(sub.ravel())[::-1][:400]
    pts = []
    for idx in flat:
        i, j = np.unravel_index(idx, sub.shape)
        if all(abs(lat[i] - p[0]) > 8 or
               min(abs(lon[j] - p[1]), 360 - abs(lon[j] - p[1])) > 15
               for p in pts):
            pts.append((float(lat[i]), float(lon[j]), float(sub[i, j])))
        if len(pts) >= 8:
            break
    print("\n=== 500 hPa fraction hotspots (20-70 deg, annual median) ===")
    for la, lo, val in pts:
        print(f"  lat={la:+.0f} lon={lo:.0f}E  frac={val:.2f}")

    with open(os.path.join(DATA_DIR, "stats.json"), "w") as fh:
        json.dump({"bands": stats, "seasonal": seasonal,
                   "hotspots_500hPa": pts}, fh, indent=2)
    print("\nStats saved to data/stats.json")


if __name__ == "__main__":
    main()

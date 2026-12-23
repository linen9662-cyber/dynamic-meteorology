#!/usr/bin/env python3
"""The Ekman spiral in the real atmosphere (ERA5).

Classical Ekman theory predicts the surface wind sits 45 degrees across the
isobars from the geostrophic wind, veering (NH) with height through the
boundary layer. This study measures the actual turning between 1000 and
850 hPa and the full 1000-850 hPa profile in ERA5, split by land/ocean,
latitude band and season. Sampling: 4 seasonal snapshots in 2024 (15th of Jan/Apr/Jul/Oct, 12 UTC),
~1 degree grid, ARCO-ERA5 public zarr (no account needed).

Usage: python analysis.py   (downloads and caches data/era5_subset.nc)
Requires: numpy, xarray, netCDF4, matplotlib, cartopy, scipy, zarr v2, fsspec.
"""
import datetime, json, os
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, xarray as xr
import cartopy.crs as ccrs, cartopy.feature as cfeature
from scipy.ndimage import gaussian_filter

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "data", "era5_subset.nc")
ARCO = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
LEVELS = [1000, 975, 950, 925, 900, 850]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10})
CLAND, COCEAN = "#c2512c", "#0e6e6e"

def load():
    if os.path.exists(CACHE):
        print("Using cached subset", CACHE); return xr.open_dataset(CACHE)
    import fsspec, zarr
    root = zarr.open_group(fsspec.get_mapper(ARCO, client_kwargs={"trust_env": True}), mode="r")
    levels = root["level"][:]; idx = [int(np.where(levels == l)[0][0]) for l in LEVELS]
    times = [datetime.datetime(2024, m, 15, 12) for m in (1, 4, 7, 10)]  # seasonal snapshots
    epoch = datetime.datetime(1900, 1, 1); data = {k: [] for k in ("u", "v")}
    names = {"u": "u_component_of_wind", "v": "v_component_of_wind"}
    for t in times:
        ti = int((t - epoch).total_seconds() // 3600)
        for k, full in names.items():
            data[k].append(root[full][ti, :, ::4, ::4][idx].astype(np.float32))
        print("fetched", t)
    lsm = root["land_sea_mask"][int((times[0] - epoch).total_seconds() // 3600), ::4, ::4].astype(np.float32)
    ds = xr.Dataset({k: (("time", "level", "latitude", "longitude"), np.stack(v)) for k, v in data.items()},
                    coords={"time": np.array(times, dtype="datetime64[ns]"), "level": LEVELS,
                            "latitude": root["latitude"][::4].astype(float),
                            "longitude": root["longitude"][::4].astype(float)})
    ds["lsm"] = (("latitude", "longitude"), lsm)
    ds.attrs = {"source": "ARCO-ERA5", "sampling": "2024 seasonal snapshots, ~1deg"}
    os.makedirs(os.path.dirname(CACHE), exist_ok=True); ds.to_netcdf(CACHE)
    return ds

def bearing(u, v):
    return np.rad2deg(np.arctan2(u, v))          # direction wind blows toward, deg from north

def wrap(d):
    return (d + 180) % 360 - 180

def main():
    ds = load(); lat, lon = ds.latitude.values, ds.longitude.values
    u, v = ds.u.values.astype(float), ds.v.values.astype(float)   # (t, lev, lat, lon)
    lsm = ds.lsm.values; months = ds.time.dt.month.values
    speed = np.hypot(u, v)
    # Turning from 1000 to 850 hPa; sign flipped in SH so positive = Ekman sense
    turn = wrap(bearing(u[:, -1], v[:, -1]) - bearing(u[:, 0], v[:, 0]))
    turn_signed = turn * np.sign(lat)[None, :, None]
    ratio = speed[:, 0] / speed[:, -1]                            # surface / 850 speed
    ok = (speed[:, -1] >= 3) & (speed[:, 0] >= 1) & (np.abs(lat) >= 15)[None, :, None]
    turn_s = np.where(ok, turn_signed, np.nan); ratio_s = np.where(ok, ratio, np.nan)

    bands = [("15-35", 15, 35), ("35-60", 35, 60), ("60-75", 60, 75)]
    stats = {"sampling": "ERA5 2024 seasonal snapshots (Jan/Apr/Jul/Oct 15th 12UTC), ~1deg; turning 1000->850 hPa, Ekman sense positive",
             "classical_ekman_deg": 45, "groups": {}}
    for surf, smask in (("ocean", lsm < 0.5), ("land", lsm >= 0.5)):
        for bname, a0, a1 in bands:
            sel = ((np.abs(lat) >= a0) & (np.abs(lat) < a1))[:, None] & smask
            t = turn_s[:, sel]; r = ratio_s[:, sel]
            stats["groups"][f"{surf} {bname}"] = {
                "median_turning_deg": float(np.nanmedian(t)),
                "iqr_turning_deg": [float(np.nanpercentile(t, 25)), float(np.nanpercentile(t, 75))],
                "median_speed_ratio_1000_over_850": float(np.nanmedian(r))}
        for seas, ms in (("Jan", [1]), ("Jul", [7])):
            sel = ((np.abs(lat) >= 35) & (np.abs(lat) < 60))[:, None] & smask
            stats["groups"][f"{surf} 35-60 {seas}"] = {
                "median_turning_deg": float(np.nanmedian(turn_s[np.isin(months, ms)][:, sel]))}
    # Median profile (midlatitudes, by surface): direction rel. to 850, speed ratio
    profile = {}
    for surf, smask in (("ocean", lsm < 0.5), ("land", lsm >= 0.5)):
        sel = ((np.abs(lat) >= 35) & (np.abs(lat) < 60))[:, None] & smask
        dirs, rats = [], []
        for li in range(len(LEVELS)):
            d = wrap(bearing(u[:, li], v[:, li]) - bearing(u[:, -1], v[:, -1])) * np.sign(lat)[None, :, None]
            d = np.where(ok, d, np.nan); r = np.where(ok, speed[:, li] / speed[:, -1], np.nan)
            dirs.append(float(np.nanmedian(d[:, sel]))); rats.append(float(np.nanmedian(r[:, sel])))
        profile[surf] = {"levels_hpa": LEVELS, "median_dir_rel_850_deg": dirs,
                         "median_speed_ratio_to_850": rats}
    stats["midlatitude_profile"] = profile
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    json.dump(stats, open(os.path.join(HERE, "data", "stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---- Fig 1: turning-angle map ----
    lon180 = np.where(lon > 180, lon - 360, lon); order = np.argsort(lon180); lon180 = lon180[order]
    field = np.nanmedian(turn_s, axis=0)
    filled = np.where(np.isfinite(field), field, np.nanmedian(field))
    smooth = gaussian_filter(filled, 1.1, mode=("nearest", "wrap"))
    smooth[~np.isfinite(field)] = np.nan
    fig = plt.figure(figsize=(11, 4.6))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 0.035], wspace=0.06)
    ax = fig.add_subplot(gs[0, 0], projection=ccrs.Robinson()); ax.set_facecolor("#d9d9d9")
    mesh = ax.contourf(lon180, lat, np.clip(smooth[:, order], -10, 50),
                       levels=np.linspace(-10, 50, 25), transform=ccrs.PlateCarree(),
                       cmap="YlOrBr", extend="both")
    ax.coastlines(linewidth=0.55, color="#333333")
    ax.add_feature(cfeature.BORDERS, linewidth=0.25, edgecolor="#666666")
    ax.gridlines(linewidth=0.3, color="#999999", alpha=0.5)
    ax.set_title("Median turning angle 1000 → 850 hPa (Ekman sense positive), ERA5 2024\n"
                 "grey: |lat| < 15° masked; classical Ekman theory predicts 45°",
                 loc="left", fontweight="bold", fontsize=11.5)
    fig.colorbar(mesh, cax=fig.add_subplot(gs[0, 1])).set_label("turning angle (degrees, median)")
    fig.savefig(os.path.join(HERE, "figures", "fig1_turning_angle_map.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 2: hodograph-style profile ----
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 5), sharey=True)
    for ax, surf, color in [(axes[0], "ocean", COCEAN), (axes[1], "land", CLAND)]:
        p = profile[surf]
        ax.plot(p["median_dir_rel_850_deg"], LEVELS, "o-", color=color, lw=2.2, ms=6)
        for d, lev in zip(p["median_dir_rel_850_deg"], LEVELS):
            ax.annotate(f"{d:.0f}°", (d, lev), textcoords="offset points", xytext=(7, 3), fontsize=9)
        ax.axvline(0, color="#888888", lw=0.8, ls="--")
        ax.axvline(-45, color="#888888", lw=0.8, ls=":")
        ax.text(-44, 985, "Ekman\n45°", fontsize=8.5, color="#666666", va="top")
        ax.set_title(f"Midlatitudes 35–60°, {surf}", fontweight="bold")
        ax.set_xlabel("Median direction relative to 850 hPa (degrees)")
        ax.grid(alpha=0.25)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    axes[0].set_ylabel("Pressure (hPa)"); axes[0].invert_yaxis()
    fig.suptitle("The real Ekman spiral: median wind turning with height (ERA5, 2024 samples)",
                 fontweight="bold")
    fig.savefig(os.path.join(HERE, "figures", "fig2_ekman_profile.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 3: bands land vs ocean ----
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8))
    for ax, (key, ylab, cap) in zip(axes, [("median_turning_deg", "Median turning angle (degrees)", 40),
                                           ("median_speed_ratio_1000_over_850", "Median speed ratio 1000/850", 1.0)]):
        x = np.arange(len(bands)); w = 0.36
        for j, (surf, color) in enumerate([("ocean", COCEAN), ("land", CLAND)]):
            vals = [stats["groups"][f"{surf} {b}"][key] for b, _, _ in bands]
            ax.bar(x + (j - 0.5) * w, vals, w, color=color, label=surf)
            for xi, val in zip(x + (j - 0.5) * w, vals):
                ax.text(xi, val + cap * 0.02, f"{val:.2f}" if cap == 1 else f"{val:.0f}°",
                        ha="center", fontsize=9, fontweight="bold")
        if cap == 40: ax.axhline(45, color="#888888", ls="--", lw=1)
        ax.set_xticks(x); ax.set_xticklabels([f"{b}°" for b, _, _ in bands])
        ax.set_xlabel("Latitude band"); ax.set_ylabel(ylab); ax.set_ylim(0, cap)
        ax.grid(axis="y", alpha=0.25); ax.legend(frameon=False)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.suptitle("Ekman turning and surface slowdown: land vs ocean (ERA5, 2024 samples)",
                 fontweight="bold")
    fig.savefig(os.path.join(HERE, "figures", "fig3_land_ocean_bands.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("done")

if __name__ == "__main__":
    main()

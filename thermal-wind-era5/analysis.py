#!/usr/bin/env python3
"""Thermal wind vs the real wind shear (ERA5).

The thermal-wind relation says the geostrophic wind shear between 850 and
500 hPa is set by the layer-mean temperature gradient. Here the layer-mean
temperature comes from the 850-500 hPa thickness (hypsometric equation), the
predicted shear is compared with the actual ERA5 wind shear V(500)-V(850),
and the mismatch is mapped and tabulated by latitude band, hemisphere and
season. Sampling matches the companion geostrophic-balance study: 12 times
in 2024 (15th of each month, 12 UTC), ~1 degree grid, ARCO-ERA5 public zarr.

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
SIBLING = os.path.join(HERE, "..", "geostrophic-balance-era5", "data", "era5_subset.nc")
ARCO = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
G, RD, OMEGA, A = 9.80665, 287.05, 7.2921e-5, 6.371e6
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10})
C850, C500 = "#c2512c", "#0e6e6e"

def load():
    for p in (CACHE, SIBLING):
        if os.path.exists(p):
            print("Using cached subset", p); return xr.open_dataset(p)
    import fsspec, zarr
    root = zarr.open_group(fsspec.get_mapper(ARCO, client_kwargs={"trust_env": True}), mode="r")
    levels = root["level"][:]; idx = [int(np.where(levels == l)[0][0]) for l in (850, 500)]
    times = [datetime.datetime(2024, m, 15, 12) for m in range(1, 13)]
    epoch = datetime.datetime(1900, 1, 1); data = {k: [] for k in "uvz"}
    names = {"u": "u_component_of_wind", "v": "v_component_of_wind", "z": "geopotential"}
    for t in times:
        ti = int((t - epoch).total_seconds() // 3600)
        for k, full in names.items():
            data[k].append(root[full][ti, :, ::4, ::4][idx].astype(np.float32))
    ds = xr.Dataset({k: (("time", "level", "latitude", "longitude"), np.stack(v))
                     for k, v in data.items()},
                    coords={"time": np.array(times, dtype="datetime64[ns]"), "level": [850, 500],
                            "latitude": root["latitude"][::4].astype(float),
                            "longitude": root["longitude"][::4].astype(float)},
                    attrs={"source": "ARCO-ERA5", "sampling": "2024 monthly 15th 12UTC, ~1deg"})
    os.makedirs(os.path.dirname(CACHE), exist_ok=True); ds.to_netcdf(CACHE)
    return ds

def grad(field, lat, lon):
    """Spherical gradient (d/dy, d/dx) of field (..., lat, lon)."""
    phi = np.deg2rad(lat)
    dphi = np.deg2rad(np.gradient(lat)); dlam = np.deg2rad(np.gradient(lon))
    fp = np.concatenate([field[..., -1:], field, field[..., :1]], axis=-1)
    d_dlam = np.gradient(fp, axis=-1)[..., 1:-1] / dlam
    shape = (1,) * (field.ndim - 2) + (len(lat), 1)
    d_dphi = np.gradient(field, axis=-2) / dphi.reshape(shape)
    return d_dphi / A, d_dlam / (A * np.cos(phi).reshape(shape))

def main():
    ds = load(); lat, lon = ds.latitude.values, ds.longitude.values
    u, v, z = ds.u.values.astype(float), ds.v.values.astype(float), ds.z.values.astype(float)
    months = ds.time.dt.month.values
    # Layer-mean temperature from thickness: Z500-Z850 = Rd*Tbar/g * ln(850/500)
    tbar = (z[:, 1] - z[:, 0]) / (RD * np.log(850 / 500))          # (time, lat, lon) K
    dTdy, dTdx = grad(tbar, lat, lon)
    f = 2 * OMEGA * np.sin(np.deg2rad(lat))
    with np.errstate(divide="ignore", invalid="ignore"):
        # Thermal wind: dVg/dlnp = -(Rd/f) k x grad(T); shear 500 minus 850
        dlnp = np.log(500 / 850)
        ut = (RD / f)[None, :, None] * dTdy * dlnp
        vt = -(RD / f)[None, :, None] * dTdx * dlnp
    du, dv = u[:, 1] - u[:, 0], v[:, 1] - v[:, 0]                  # actual shear
    err = np.hypot(du - ut, dv - vt); mag = np.hypot(du, dv); magt = np.hypot(ut, vt)
    frac = err / mag
    cosang = (du * ut + dv * vt) / (mag * magt)
    angle = np.rad2deg(np.arccos(np.clip(cosang, -1, 1)))
    ratio = magt / mag
    bad = (np.abs(lat) < 5)[None, :, None] | (mag < 3)
    for arr in (frac, angle, ratio): arr[bad] = np.nan

    bands = [("Tropics 5-20", 5, 20), ("Subtropics 20-35", 20, 35),
             ("Midlatitudes 35-60", 35, 60), ("High lat 60-85", 60, 85)]
    stats = {"sampling": "ERA5 2024, 15th monthly 12UTC, ~1deg, shear 500-850 hPa",
             "layer_mean_T_global_K": float(np.nanmean(tbar)), "bands": {}}
    for name, a0, a1 in bands:
        for hemi, sgn in (("NH", 1), ("SH", -1)):
            sel = (np.abs(lat) >= a0) & (np.abs(lat) < a1) & (np.sign(lat) == sgn)
            stats["bands"][f"{name} {hemi}"] = {
                "median_rel_error": float(np.nanmedian(frac[:, sel])),
                "median_angle_deg": float(np.nanmedian(angle[:, sel])),
                "median_mag_ratio_pred_over_actual": float(np.nanmedian(ratio[:, sel])),
                "median_actual_shear_ms": float(np.nanmedian(mag[:, sel]))}
    for seas, ms in (("DJF", [12, 1, 2]), ("JJA", [6, 7, 8])):
        sel_t = np.isin(months, ms)
        for hemi, sgn in (("NH", 1), ("SH", -1)):
            sel = (np.abs(lat) >= 35) & (np.abs(lat) < 60) & (np.sign(lat) == sgn)
            stats[f"midlat_{seas}_{hemi}_rel_error"] = float(np.nanmedian(frac[sel_t][:, sel]))
    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    json.dump(stats, open(os.path.join(HERE, "data", "stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---- Fig 1: maps of relative error and angle ----
    lon180 = np.where(lon > 180, lon - 360, lon); order = np.argsort(lon180); lon180 = lon180[order]
    def smooth(field):
        filled = np.where(np.isfinite(field), field, np.nanmedian(field))
        out = gaussian_filter(filled, 1.1, mode=("nearest", "wrap"))
        out[~np.isfinite(field)] = np.nan; return out
    fig = plt.figure(figsize=(11, 6.4))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.035], hspace=0.18, wspace=0.06)
    panels = [(np.nanmedian(frac, axis=0), 0.6, "YlOrRd",
               "(a) Relative shear error |actual − thermal| / |actual|",
               "relative error (median, capped at 0.6)"),
              (np.nanmedian(angle, axis=0), 40, "YlGnBu",
               "(b) Angle between actual and thermal shear",
               "angle (degrees, median, capped at 40)")]
    for i, (field, cap, cmap_name, title, label) in enumerate(panels):
        ax = fig.add_subplot(gs[i, 0], projection=ccrs.Robinson())
        ax.set_facecolor("#d9d9d9")
        mesh = ax.contourf(lon180, lat, np.clip(smooth(field[:, order]), 0, cap),
                           levels=np.linspace(0, cap, 25), transform=ccrs.PlateCarree(),
                           cmap=cmap_name, extend="max")
        ax.coastlines(linewidth=0.55, color="#333333")
        ax.add_feature(cfeature.BORDERS, linewidth=0.25, edgecolor="#666666")
        ax.gridlines(linewidth=0.3, color="#999999", alpha=0.5)
        ax.set_title(title, loc="left", fontweight="bold")
        cax = fig.add_subplot(gs[i, 1]); fig.colorbar(mesh, cax=cax).set_label(label)
    fig.suptitle("Thermal wind (850–500 hPa) vs actual ERA5 shear, 12 sample times in 2024\n"
                 "grey band: |lat| < 5°, masked", fontsize=12.5, fontweight="bold")
    fig.savefig(os.path.join(HERE, "figures", "fig1_shear_error_map.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 2: zonal profiles ----
    fig, axes = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    for ax, arr, ylab, cap in [(axes[0], frac, "Median relative error", 0.9),
                               (axes[1], angle, "Median angle (degrees)", 60)]:
        q25, med, q75 = (np.nanpercentile(arr, q, axis=(0, 2)) for q in (25, 50, 75))
        ax.fill_between(lat, q25, q75, color=C500, alpha=0.16, lw=0)
        ax.plot(lat, med, color=C500, lw=2.2, label="annual median (IQR shaded)")
        for ms, ls, lab in (([12, 1, 2], "--", "DJF"), ([6, 7, 8], ":", "JJA")):
            ax.plot(lat, np.nanmedian(arr[np.isin(months, ms)], axis=(0, 2)),
                    color=C850, lw=1.2, ls=ls, label=lab)
        ax.axvspan(-5, 5, color="#cccccc", alpha=0.6)
        ax.set_xlim(-85, 85); ax.set_ylim(0, cap); ax.set_ylabel(ylab); ax.grid(alpha=0.25)
        ax.legend(frameon=False, fontsize=9, ncol=3)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    axes[1].set_xlabel("Latitude (degrees)")
    axes[0].set_title("Thermal-wind shear error vs latitude (zonal median, ERA5 2024)",
                      fontweight="bold", loc="left")
    fig.savefig(os.path.join(HERE, "figures", "fig2_zonal_profile.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 3: latitude bands ----
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8), sharey=True)
    for ax, hemi in zip(axes, ("NH", "SH")):
        x = np.arange(len(bands)); w = 0.36
        for j, (key, color, lab) in enumerate([("median_rel_error", C850, "relative error"),
                                              ("median_angle_deg", C500, "angle / 100 (deg)")]):
            vals = [stats["bands"][f"{n} {hemi}"][key] / (100 if j else 1) for n, _, _ in bands]
            ax.bar(x + (j - 0.5) * w, vals, w, color=color, label=lab)
            for xi, val in zip(x + (j - 0.5) * w, vals):
                ax.text(xi, val + 0.015, f"{val:.2f}", ha="center", fontsize=9, fontweight="bold")
        ax.set_xticks(x); ax.set_xticklabels([n.replace(" ", "\n", 1) for n, _, _ in bands], fontsize=9)
        ax.set_title("Northern Hemisphere" if hemi == "NH" else "Southern Hemisphere", fontweight="bold")
        ax.set_ylim(0, 0.85); ax.grid(axis="y", alpha=0.25)
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    axes[0].set_ylabel("Median value"); axes[0].legend(frameon=False)
    fig.suptitle("Thermal-wind shear error by latitude band (ERA5, 2024 samples)", fontweight="bold")
    fig.savefig(os.path.join(HERE, "figures", "fig3_latitude_bands.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("done")

if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""The western Pacific subtropical high, 1979-2024: 5880-gpm indices from ERA5 monthly means.

The western Pacific subtropical high (WPSH) is the system that steers the East
Asian summer monsoon: where its ridge sits and how far west it reaches decide
where the mei-yu rain belt sits. Operational centres (e.g. CMA) summarise it
with indices built on the 5880-gpm contour of 500-hPa geopotential height.
This script builds a 46-year version of those indices from ERA5 monthly-mean
fields and asks: is the high getting bigger, moving north, or reaching
further west?

Data: ERA5 monthly-averaged reanalysis (reanalysis-era5-pressure-levels-
monthly-means via the Copernicus Climate Data Store), 500-hPa geopotential,
1979-2024 all months, 90-180E / 0-55N at the native 0.25-degree grid.
Downloading needs a free CDS account and ~/.cdsapirc (cdsapi); the cached
netCDF in data/ is not committed to the repository.

Indices (per monthly field, Z = geopotential / g in gpm):
  - Area index: area (10^6 km^2) of the largest connected Z >= 5880 region
    inside 110-180E, 10.5-49.5N (a CMA-like domain).
  - West ridge point: westernmost longitude of that connected region within
    15-40N (search domain extends to 90E).
  - Ridge latitude: latitude of the maximum of the 120-150E zonal-mean
    profile of the smoothed field, searched over 10.5-45N.
  - Intensity: mean Z inside the 5880 region; also domain-mean Z (110-180E,
    10.5-49.5N) as a thermal-expansion context series.
Summer (JJA) values are indices of the JJA-mean field (the mean of
  the three monthly-mean fields); averaging monthly indices instead is
  reported as a sensitivity check. Trends are OLS per decade with 95%
  confidence intervals, exact p-values and Newey-West (HAC, lag 3)
  autocorrelation-robust p-values.

Usage: python analysis.py   (downloads/caches data/era5_z500_monthly_cds.nc
via cdsapi if absent, redraws figures, writes data/stats.json; the cache
is not committed to the repository)
Requires: numpy, xarray, netCDF4, matplotlib, cartopy, scipy, cdsapi.
"""
import datetime
import json
import os
from concurrent.futures import ThreadPoolExecutor, as_completed

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from scipy import ndimage, stats as st

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figures")
CACHE = os.path.join(DATA_DIR, "era5_z500_monthly_cds.nc")
YEARS = list(range(1979, 2025))
G = 9.80665


plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10})
C_AREA, C_RIDGE, C_WEST = "#c2512c", "#0e6e6e", "#38618c"


def download_subset():
    """Load CDS monthly-mean Z500 fields, downloading via cdsapi if absent."""
    if not os.path.exists(CACHE):
        import cdsapi
        os.makedirs(DATA_DIR, exist_ok=True)
        cdsapi.Client().retrieve(
            "reanalysis-era5-pressure-levels-monthly-means",
            {"product_type": "monthly_averaged_reanalysis",
             "variable": "geopotential", "pressure_level": "500",
             "year": [str(y) for y in YEARS],
             "month": [f"{m:02d}" for m in range(1, 13)],
             "time": "00:00", "area": [55, 90, 0, 180],
             "grid": [0.25, 0.25], "data_format": "netcdf",
             "download_format": "unarchived"}, CACHE)
    ds = xr.open_dataset(CACHE)
    ds = ds.rename({"valid_time": "time"}).isel(pressure_level=0)
    ds = ds.sortby("latitude")
    return ds[["z"]]


def monthly_indices(Z, lat, lon):
    """5880-gpm indices for one monthly height field Z (gpm, lat x lon)."""
    dlat = np.deg2rad(abs(lat[1] - lat[0]))
    dlon = np.deg2rad(abs(lon[1] - lon[0]))
    cell_km2 = (6371.0 ** 2) * dlat * dlon * np.cos(np.deg2rad(lat))  # per row
    mask = Z >= 5880.0
    lab, n = ndimage.label(mask, structure=np.ones((3, 3)))
    out = {"area_1e6km2": 0.0, "west_ridge_lon": np.nan, "ridge_lat": np.nan,
           "intensity_mean_Z": np.nan, "max_Z": float(Z.max())}
    # Domain-mean height (thermal-expansion context), CMA-like box.
    box = (lat >= 10.5) & (lat <= 49.5)
    cols = (lon >= 110) & (lon <= 180)
    w = np.cos(np.deg2rad(lat[box]))
    out["domain_mean_Z"] = float(
        (Z[np.ix_(box, cols)].mean(axis=1) * w).sum() / w.sum())
    # Ridge latitude: max of 120-150E zonal-mean smoothed profile, 10.5-45N.
    # Defined even when no 5880 contour exists (winter ridge sits further south).
    prof_rows = (lat >= 10.5) & (lat <= 45)
    prof_cols = (lon >= 120) & (lon <= 150)
    profile = ndimage.gaussian_filter(Z, 6.0)[np.ix_(prof_rows, prof_cols)]
    profile = profile.mean(axis=1)
    out["ridge_lat"] = float(lat[prof_rows][int(np.argmax(profile))])
    if n == 0:
        return out
    sizes = ndimage.sum(mask, lab, range(1, n + 1))
    comp = lab == (int(np.argmax(sizes)) + 1)
    # Area: part of the main component inside the CMA-like box.
    comp_box = comp.copy()
    comp_box[~box, :] = False
    comp_box[:, ~cols] = False
    out["area_1e6km2"] = float(
        (comp_box.sum(axis=1) * cell_km2).sum() / 1e6)
    if comp_box.any():
        out["intensity_mean_Z"] = float(Z[comp_box].mean())
    # West ridge point: westernmost longitude of the component, 15-40N.
    band = (lat >= 15) & (lat <= 40)
    west_cols = np.where(comp[band].any(axis=0))[0]
    if len(west_cols):
        out["west_ridge_lon"] = float(lon[west_cols.min()])
    return out


def trend(years, values):
    ok = np.isfinite(values)
    x, y = years[ok].astype(float), values[ok]
    r = st.linregress(x, y)
    n = len(x)
    tcrit = st.t.ppf(0.975, n - 2)
    ci = [float((r.slope - tcrit * r.stderr) * 10),
          float((r.slope + tcrit * r.stderr) * 10)]
    # Newey-West HAC (lag 3) slope standard error
    X = np.column_stack([np.ones(n), x - x.mean()])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    e = y - X @ beta
    XtX_inv = np.linalg.inv(X.T @ X)
    meat = (X * e[:, None]).T @ (X * e[:, None])
    for lag in range(1, 4):
        w = 1 - lag / 4.0
        G = (X[lag:] * e[lag:, None]).T @ (X[:-lag] * e[:-lag, None])
        meat += w * (G + G.T)
    cov = XtX_inv @ meat @ XtX_inv
    se_nw = float(np.sqrt(cov[1, 1]))
    p_nw = float(2 * st.t.sf(abs(beta[1] / se_nw), n - 2)) if se_nw > 0 else float("nan")
    lag1 = float(np.corrcoef(e[:-1], e[1:])[0, 1]) if n > 3 else float("nan")
    return {"per_decade": float(r.slope * 10), "ci95": ci,
            "p": float(r.pvalue), "p_newey_west": p_nw,
            "resid_lag1_autocorr": lag1,
            "r": float(r.rvalue), "n": int(n)}


def main():
    ds = download_subset()
    lat, lon = ds.latitude.values, ds.longitude.values
    Z = ds.z.values.astype(float) / G
    years_all = ds.time.dt.year.values
    months_all = ds.time.dt.month.values

    keys = ["area_1e6km2", "west_ridge_lon", "ridge_lat",
            "intensity_mean_Z", "domain_mean_Z", "max_Z"]
    monthly = {k: np.full(len(Z), np.nan) for k in keys}
    for i in range(len(Z)):
        idx = monthly_indices(Z[i], lat, lon)
        for k in keys:
            monthly[k][i] = idx[k]

    # Summer (JJA) yearly series: indices of the JJA-mean field (mean of the
    # three monthly-mean fields). Averaging the monthly *indices* instead is
    # kept as a sensitivity check in stats.json.
    jja = {k: [] for k in keys}
    jja_monthly_mean = {k: [] for k in keys}
    for y in YEARS:
        sel = (years_all == y) & np.isin(months_all, [6, 7, 8])
        idx = monthly_indices(Z[sel].mean(axis=0), lat, lon)
        for k in keys:
            jja[k].append(idx[k])
            jja_monthly_mean[k].append(np.nanmean(monthly[k][sel]))
    jja = {k: np.array(v) for k, v in jja.items()}
    jja_monthly_mean = {k: np.array(v) for k, v in jja_monthly_mean.items()}
    yrs = np.array(YEARS, dtype=float)

    stats = {"sampling": "ERA5 monthly-averaged reanalysis (CDS) 500hPa "
                         "geopotential, 0.25deg, 90-180E 0-55N, 1979-2024",
             "jja_trends": {}, "jja_extremes": {}, "monthly_climatology": {}}
    for k in keys:
        stats["jja_trends"][k] = trend(yrs, jja[k])
        v = jja[k]
        stats["jja_extremes"][k] = {
            "mean": float(np.nanmean(v)), "std": float(np.nanstd(v)),
            "max_year": int(YEARS[int(np.nanargmax(v))]),
            "max_value": float(np.nanmax(v)),
            "min_year": int(YEARS[int(np.nanargmin(v))]),
            "min_value": float(np.nanmin(v)),
            "mean_1979_1988": float(np.nanmean(v[yrs <= 1988])),
            "mean_2015_2024": float(np.nanmean(v[yrs >= 2015]))}
    for m in range(1, 13):
        sel = months_all == m
        stats["monthly_climatology"][str(m)] = {
            k: {"mean": float(np.nanmean(monthly[k][sel])),
                "std": float(np.nanstd(monthly[k][sel])),
                "n_valid": int(np.isfinite(monthly[k][sel]).sum())}
            for k in keys}
    # Correlations among summer indices (descriptive, not causal).
    stats["jja_correlations"] = {}
    for a, b in [("area_1e6km2", "west_ridge_lon"),
                 ("area_1e6km2", "ridge_lat"),
                 ("west_ridge_lon", "ridge_lat"),
                 ("area_1e6km2", "domain_mean_Z")]:
        ok = np.isfinite(jja[a]) & np.isfinite(jja[b])
        r = st.pearsonr(jja[a][ok], jja[b][ok])
        stats["jja_correlations"][f"{a} vs {b}"] = {
            "r": float(r[0]), "p": float(r[1])}
    stats["jja_series"] = {k: [None if not np.isfinite(v) else float(v)
                               for v in jja[k]] for k in keys}
    stats["jja_trends_mean_of_monthly_indices_sensitivity"] = {
        k: trend(yrs, jja_monthly_mean[k]) for k in keys}
    stats["years"] = YEARS
    # Indices of period-mean fields (what Fig. 1 shows).
    stats["period_mean_field_indices"] = {}
    for label, sel in [("1979-2001 JJA", (years_all <= 2001)
                        & np.isin(months_all, [6, 7, 8])),
                       ("2002-2024 JJA", (years_all >= 2002)
                        & np.isin(months_all, [6, 7, 8])),
                       ("1979-2001 Jul", (years_all <= 2001)
                        & (months_all == 7)),
                       ("2002-2024 Jul", (years_all >= 2002)
                        & (months_all == 7))]:
        stats["period_mean_field_indices"][label] = monthly_indices(
            Z[sel].mean(axis=0), lat, lon)

    os.makedirs(DATA_DIR, exist_ok=True)
    with open(os.path.join(DATA_DIR, "stats.json"), "w") as fh:
        json.dump(stats, fh, indent=2)
    print(json.dumps({k: stats[k] for k in
                      ("jja_trends", "jja_extremes", "jja_correlations")},
                     indent=2))

    make_figures(ds, Z, lat, lon, years_all, months_all, monthly, jja, stats)
    print("done")


def make_figures(ds, Z, lat, lon, years_all, months_all, monthly, jja, stats):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    os.makedirs(FIG_DIR, exist_ok=True)
    yrs = np.array(YEARS, dtype=float)

    # ---- Fig 1: JJA mean height field, first vs last 22 years ----
    fig = plt.figure(figsize=(10.5, 7.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.035], hspace=0.22, wspace=0.05)
    cmap = plt.get_cmap("YlOrRd").copy()
    panels = [("1979-2001", (years_all <= 2001)), ("2002-2024", (years_all >= 2002))]
    mesh = None
    for i, (label, ysel) in enumerate(panels):
        sel = ysel & np.isin(months_all, [6, 7, 8])
        field = ndimage.gaussian_filter(Z[sel].mean(axis=0), 4.0)
        ax = fig.add_subplot(gs[i, 0], projection=ccrs.PlateCarree())
        ax.set_extent([92, 180, 2, 54], crs=ccrs.PlateCarree())
        mesh = ax.contourf(lon, lat, np.clip(field, 5760, 5920),
                           levels=np.linspace(5760, 5920, 33),
                           cmap=cmap, extend="both", transform=ccrs.PlateCarree())
        ax.contour(lon, lat, field, levels=np.arange(5760, 5921, 40),
                   colors="#666666", linewidths=0.5, transform=ccrs.PlateCarree())
        cs = ax.contour(lon, lat, field, levels=[5880], colors="#8b1a1a",
                        linewidths=2.4, transform=ccrs.PlateCarree())
        ax.clabel(cs, fmt={5880: "5880"}, fontsize=9)
        ax.coastlines(linewidth=0.7, color="#333333")
        ax.add_feature(cfeature.BORDERS, linewidth=0.3, edgecolor="#777777")
        gl = ax.gridlines(draw_labels=True, linewidth=0.3, color="#999999",
                          alpha=0.5)
        gl.top_labels = gl.right_labels = False
        ax.set_title(f"({chr(97 + i)}) JJA mean 500-hPa height, {label}",
                     loc="left", fontweight="bold")
        if i == 0:
            ax.annotate("5880-gpm contour:\nthe subtropical high",
                        xy=(144, 24.5), xytext=(-168, -52), textcoords="offset points",
                        transform=ccrs.PlateCarree(), fontsize=9,
                        arrowprops=dict(arrowstyle="-", lw=0.8, color="#333333"))
    cax = fig.add_subplot(gs[:, 1])
    cb = fig.colorbar(mesh, cax=cax, ticks=np.arange(5760, 5921, 40))
    cb.set_label("Geopotential height (gpm, capped 5760-5920)")
    fig.suptitle("Western Pacific subtropical high in summer (ERA5 monthly means)",
                 fontsize=12.5, fontweight="bold")
    fig.savefig(os.path.join(FIG_DIR, "fig1_jja_height_field.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 2: JJA index time series ----
    panels2 = [("area_1e6km2", "Area index (10$^6$ km$^2$)", C_AREA),
               ("ridge_lat", "Ridge latitude (°N)", C_RIDGE),
               ("west_ridge_lon", "West ridge point (°E)", C_WEST)]
    fig, axes = plt.subplots(3, 1, figsize=(10, 7.4), sharex=True)
    for ax, (key, ylabel, color) in zip(axes, panels2):
        v = jja[key]
        ax.plot(yrs, v, "o-", color=color, lw=1.6, ms=4)
        ok = np.isfinite(v)
        ax.plot(yrs, np.polyval(np.polyfit(yrs[ok], v[ok], 1), yrs),
                color=color, lw=1.2, ls="--", alpha=0.75)
        tr = stats["jja_trends"][key]
        ax.set_ylabel(ylabel)
        ptxt = f"{tr['p']:.1e}" if tr['p'] < 0.001 else f"{tr['p']:.3f}"
        ax.set_title(f"trend {tr['per_decade']:+.2f}/decade (p = {ptxt})",
                     loc="right", fontsize=10)
        ax.grid(alpha=0.25)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        imax, imin = int(np.nanargmax(v)), int(np.nanargmin(v))
        for ii, lab in [(imax, "max"), (imin, "min")]:
            dx = -62 if yrs[ii] > 2016 else 6
            ax.annotate(f"{YEARS[ii]}: {v[ii]:.1f}", xy=(yrs[ii], v[ii]),
                        xytext=(dx, 8),
                        textcoords="offset points", fontsize=8.5,
                        arrowprops=dict(arrowstyle="-", lw=0.6, color="#555555"))
    axes[0].set_title("Summer (JJA) subtropical-high indices, 1979-2024",
                      loc="left", fontweight="bold", fontsize=12)
    axes[-1].set_xlabel("Year")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig2_jja_indices_timeseries.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 3: monthly climatology (seasonal cycle) ----
    mon = np.arange(1, 13)
    fig, axes = plt.subplots(3, 1, figsize=(10, 7.4), sharex=True)
    # (a) area bars with values on top
    area = np.array([stats["monthly_climatology"][str(m)]["area_1e6km2"]["mean"]
                     for m in mon])
    area_sd = np.array([stats["monthly_climatology"][str(m)]["area_1e6km2"]["std"]
                        for m in mon])
    axes[0].bar(mon, area, 0.68, color=C_AREA, alpha=0.9,
                yerr=[np.minimum(area_sd, area), area_sd], capsize=3,
                error_kw=dict(lw=1.0))
    for x, val, sd in zip(mon, area, area_sd):
        axes[0].text(x, val + sd + 0.3, f"{val:.1f}", ha="center", fontsize=8.5,
                     fontweight="bold")
    axes[0].set_ylim(0, max(14.5, (area + area_sd).max() * 1.18))
    axes[0].set_ylabel("Area index\n(10$^6$ km$^2$)")
    axes[0].set_title("Seasonal cycle of the subtropical high (1979-2024 "
                      "climatology, whiskers = 1 std)", loc="left",
                      fontweight="bold", fontsize=12)
    # (b) ridge latitude, (c) west ridge point: line + IQR-style std band
    for ax, key, ylabel, color in [
            (axes[1], "ridge_lat", "Ridge latitude (°N)", C_RIDGE),
            (axes[2], "west_ridge_lon", "West ridge point (°E)", C_WEST)]:
        mean = np.array([stats["monthly_climatology"][str(m)][key]["mean"]
                         for m in mon])
        sd = np.array([stats["monthly_climatology"][str(m)][key]["std"]
                       for m in mon])
        ax.fill_between(mon, mean - sd, mean + sd, color=color, alpha=0.16, lw=0)
        ax.plot(mon, mean, "o-", color=color, lw=2.2, ms=5)
        for x, val in zip(mon, mean):
            ax.annotate(f"{val:.0f}", xy=(x, val), xytext=(0, 7),
                        textcoords="offset points", ha="center", fontsize=8.5,
                        fontweight="bold")
        ax.set_ylabel(ylabel)
    for ax in axes:
        ax.set_xticks(mon)
        ax.set_xticklabels(["Jan", "Feb", "Mar", "Apr", "May", "Jun",
                            "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"])
        ax.grid(alpha=0.25)
        ax.set_xlim(0.4, 12.6)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
    axes[2].invert_yaxis()  # further west = stronger westward reach, up
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_seasonal_cycle.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("Figures written to", FIG_DIR)


if __name__ == "__main__":
    main()

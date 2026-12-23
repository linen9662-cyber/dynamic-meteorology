#!/usr/bin/env python3
"""The western Pacific subtropical high, 1979-2022: 5880-gpm indices from ERA5.

The western Pacific subtropical high (WPSH) is the system that steers the East
Asian summer monsoon: where its ridge sits and how far west it reaches decide
where the mei-yu rain belt sits. Operational centres (e.g. CMA) summarise it
with indices built on the 5880-gpm contour of 500-hPa geopotential height.
This script builds a 44-year version of those indices from ERA5 and asks:
is the high getting bigger, moving north, or reaching further west?

Data route (read this before reproducing):
  The companion studies read the public ARCO-ERA5 zarr directly, but that
  store is chunked as (1 hour x 37 levels x whole globe) = 154 MB per chunk,
  so 528 monthly samples would mean ~80 GB of chunk downloads to extract a
  regional subset. Instead this script reads the WeatherBench2 copy of ERA5
  (same reanalysis, conservatively regridded to 1.5 degrees, 6-hourly, public
  Google Cloud bucket, no account needed), whose chunks are ~7.6 MB. That
  store ends 2023-01-10, so the series is 1979-2022 rather than 1979-2024.
  Each calendar month is represented by the mean of the eight 6-hourly fields
  in the 2-day window containing the 15th at 12 UTC (one chunk contains
  exactly those eight fields) -- a 2-day mean, NOT a monthly mean. Indices
  therefore carry synoptic noise that operational monthly-mean indices do not;
  see Limitations in README.md.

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
  the three monthly windows); averaging monthly indices instead is reported
  as a sensitivity check.

Usage: python analysis.py   (downloads/caches data/era5_z500_subset.nc,
redraws figures, writes data/stats.json; first download ~50 min through a
slow proxy, ~4 GB of chunks for a ~10 MB subset -- the cache is not committed
to the repository)
Requires: numpy, xarray, netCDF4, matplotlib, cartopy, scipy, zarr (v2), fsspec.
Behind an HTTP proxy, fsspec/aiohttp needs trust_env=True (set below).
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
CACHE = os.path.join(DATA_DIR, "era5_z500_subset.nc")
MONTH_CACHE = os.path.join(DATA_DIR, "cache_months")

WB2_URL = ("https://storage.googleapis.com/weatherbench2/datasets/era5/"
           "1959-2023_01_10-6h-240x121_equiangular_with_poles_conservative.zarr")
YEARS = list(range(1979, 2023))
G = 9.80665
# Grid indices in the WB2 store: lon 0..358.5 step 1.5 (dim order time, level,
# longitude, latitude), lat -90..90 step 1.5. Subset: 90-180E, 0-55.5N.
LON_IDX = slice(60, 121)
LAT_IDX = slice(60, 98)

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10})
C_AREA, C_RIDGE, C_WEST = "#c2512c", "#0e6e6e", "#38618c"


def download_subset():
    """Fetch monthly 2-day-window mean Z500 fields and cache them as netCDF."""
    if os.path.exists(CACHE):
        print("Using cached subset", CACHE)
        return xr.open_dataset(CACHE)
    import fsspec
    import zarr

    os.makedirs(MONTH_CACHE, exist_ok=True)
    root = zarr.open_consolidated(
        fsspec.get_mapper(WB2_URL, client_kwargs={"trust_env": True}), mode="r")
    g = root["geopotential"]
    level_idx = int(np.where(root["level"][:] == 500)[0][0])
    lat = root["latitude"][LAT_IDX].astype(float)
    lon = root["longitude"][LON_IDX].astype(float)
    epoch = datetime.datetime(1959, 1, 1)  # WB2 time: 6-hourly from 1959-01-01

    def fetch(ym):
        y, m = ym
        path = os.path.join(MONTH_CACHE, f"{y}_{m:02d}.npz")
        if os.path.exists(path):
            return ym
        t_idx = int((datetime.datetime(y, m, 15, 12) - epoch)
                    .total_seconds() // 3600) // 6
        t0 = (t_idx // 8) * 8  # chunk = 8 consecutive 6-hourly fields (2 days)
        for attempt in range(4):  # proxy connections occasionally stall
            try:
                arr = g[t0:t0 + 8, level_idx, LON_IDX, LAT_IDX]  # (8, lon, lat)
                break
            except Exception:
                if attempt == 3:
                    raise
        arr = np.transpose(arr, (0, 2, 1)).astype(np.float32)
        np.savez_compressed(path, window_mean=arr.mean(axis=0),
                            snapshot15=arr[t_idx - t0], lat=lat, lon=lon)
        return ym

    todo = [(y, m) for y in YEARS for m in range(1, 13)]
    print(f"Fetching {len(todo)} monthly windows from WeatherBench2 ERA5 ...")
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(fetch, ym) for ym in todo]
        for i, fut in enumerate(as_completed(futs), 1):
            fut.result()
            if i % 48 == 0:
                print(f"  {i}/{len(todo)} months")
    fields, snaps, times = [], [], []
    for y, m in todo:
        d = np.load(os.path.join(MONTH_CACHE, f"{y}_{m:02d}.npz"))
        fields.append(d["window_mean"])
        snaps.append(d["snapshot15"])
        times.append(datetime.datetime(y, m, 15, 12))
    ds = xr.Dataset(
        {"z": (("time", "latitude", "longitude"), np.stack(fields)),
         "z_snapshot": (("time", "latitude", "longitude"), np.stack(snaps))},
        coords={"time": np.array(times, dtype="datetime64[ns]"),
                "latitude": lat, "longitude": lon},
        attrs={"source": "ERA5 via WeatherBench2 public copy (1.5 deg, 6-hourly)",
               "sampling": "mean of eight 6-hourly fields in the 2-day window "
                           "containing the 15th 12 UTC, 1979-2022, 90-180E 0-55.5N",
               "level": "500 hPa"})
    ds["z"].attrs["units"] = "m2 s-2"
    os.makedirs(DATA_DIR, exist_ok=True)
    ds.to_netcdf(CACHE)
    print("Cached subset ->", CACHE)
    return ds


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
    profile = ndimage.gaussian_filter(Z, 1.0)[np.ix_(prof_rows, prof_cols)]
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
    r = st.linregress(years[ok], values[ok])
    return {"per_decade": float(r.slope * 10), "p": float(r.pvalue),
            "r": float(r.rvalue), "n": int(ok.sum())}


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
    # three monthly 2-day windows). Averaging the monthly *indices* instead
    # amplifies the 5880 threshold nonlinearity (a weak 2-day window can have
    # zero area); that variant is kept as a sensitivity check in stats.json.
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

    stats = {"sampling": "ERA5 (WeatherBench2 copy, 1.5deg) 500hPa geopotential; "
                         "monthly value = mean of eight 6-hourly fields in the "
                         "2-day window containing the 15th 12UTC; 1979-2022",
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
            "mean_2013_2022": float(np.nanmean(v[yrs >= 2013]))}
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
    for label, sel in [("1979-2000 JJA", (years_all <= 2000)
                        & np.isin(months_all, [6, 7, 8])),
                       ("2001-2022 JJA", (years_all >= 2001)
                        & np.isin(months_all, [6, 7, 8])),
                       ("1979-2000 Jul", (years_all <= 2000)
                        & (months_all == 7)),
                       ("2001-2022 Jul", (years_all >= 2001)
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
    panels = [("1979-2000", (years_all <= 2000)), ("2001-2022", (years_all >= 2001))]
    mesh = None
    for i, (label, ysel) in enumerate(panels):
        sel = ysel & np.isin(months_all, [6, 7, 8])
        field = ndimage.gaussian_filter(Z[sel].mean(axis=0), 0.8)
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
    fig.suptitle("Western Pacific subtropical high in summer (ERA5, 2-day window "
                 "means)", fontsize=12.5, fontweight="bold")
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
        ax.set_title(f"trend {tr['per_decade']:+.2f}/decade (p = {tr['p']:.3f})",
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
    axes[0].set_title("Summer (JJA) subtropical-high indices, 1979-2022",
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
    axes[0].set_ylim(0, 14.5)
    axes[0].set_ylabel("Area index\n(10$^6$ km$^2$)")
    axes[0].set_title("Seasonal cycle of the subtropical high (1979-2022 "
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
    axes[2].text(0.4, 158, "winter means use only years with a 5880 contour "
                           "(Feb: 18/44); treat with care", fontsize=8,
                 color="#555555")
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "fig3_seasonal_cycle.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("Figures written to", FIG_DIR)


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Atmospheric-river landfall statistics from ERA5 IVT, 2024.

Textbook picture: atmospheric rivers are narrow corridors of intense
integrated water vapour transport (IVT) that deliver much of the
midlatitude coastal precipitation when they make landfall. This project
tests that picture with a deliberately simple, transparent detector --
IVT above 250 kg/m/s (the classic Ralph et al. threshold) -- applied to
two contrasting coasts: western North America, where landfalling
atmospheric rivers are a winter phenomenon, and East Asia, where the
summer monsoon drives the moisture transport.

Data: ERA5 vertical integral of eastward/northward water vapour flux
(IVT components, kg/m/s) and total precipitation from the public
ARCO-ERA5 zarr archive (no account needed), sampled at 12 UTC every
3rd day of 2024 (122 samples) on a ~1 degree grid (every 4th 0.25
degree point). Daily sampling was reduced to every 3rd day because
ARCO-ERA5 stores each hour as one global chunk (~8 MB for the three
variables), so 366 daily samples would download ~2.9 GB even though
only two regions are kept; 122 samples keep the download near 1 GB.
Only the two map regions below are cached locally.

A "landfall-proxy day" for a coast is a sampled day on which at least
25% of the coastal box area (cosine-latitude weighted) has
IVT > 250 kg/m/s. This is a threshold-only proxy: unlike operational
atmospheric-river catalogues (e.g. Guan & Waliser, ARDT) it imposes no
length/width/direction geometry, so in East Asia it also counts broad
monsoon moisture plumes. That contrast is part of the result and is
discussed in the README. Annual/monthly landfall-day numbers are
estimates: sampled-day fractions scaled to the full calendar period.

Usage: python analysis.py
  Downloads/caches data/cache_days/*.npz (resumable; cache is not
  committed to the repository), writes data/era5_ivt_regions.nc,
  data/stats.json and figures/fig1..fig3.
Requires: numpy, xarray, netCDF4, matplotlib, scipy, cartopy,
zarr v2, fsspec.
"""
import datetime, json, os, threading, time
from concurrent.futures import ThreadPoolExecutor, as_completed

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
import xarray as xr
from scipy.ndimage import gaussian_filter
import cartopy.crs as ccrs
import cartopy.feature as cfeature

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE_DIR = os.path.join(HERE, "data", "cache_days")
COMBINED = os.path.join(HERE, "data", "era5_ivt_regions.nc")
ARCO = ("https://storage.googleapis.com/gcp-public-data-arco-era5/ar/"
        "full_37-1h-0p25deg-chunk-1.zarr-v3")
VARS = {"uflux": "vertical_integral_of_eastward_water_vapour_flux",
        "vflux": "vertical_integral_of_northward_water_vapour_flux",
        "tp": "total_precipitation"}
STEP_DAYS = 3                      # every 3rd day (see docstring)
THRESHOLD = 250.0                  # kg/m/s, classic AR IVT threshold
LANDFALL_FRACTION = 0.25           # >=25% of coastal box above threshold
# Map regions kept from the global fields (lat_min, lat_max, lon_min, lon_max;
# longitude in 0..360). Coastal boxes are subsets used for the statistics.
MAP_REGIONS = {"na": (18, 62, 195, 265),    # North America, -165..-95
               "ea": (12, 58, 85, 160)}     # East Asia
COAST_BOXES = {"na": (33, 49, 235, 243),    # California to Washington coast
               "ea": (24, 41, 118, 131)}    # S. China / E. China Sea / Korea / S. Japan
REGION_NAMES = {"na": "North America west coast", "ea": "East Asia coast"}
C_NA, C_EA = "#0e6e6e", "#c2512c"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10})

SAMPLE_DAYS = [datetime.datetime(2024, 1, 1, 12) + datetime.timedelta(days=STEP_DAYS * i)
               for i in range(122)]          # 2024-01-01 .. 2024-12-29
LAT1 = np.arange(90, -91, -1.0)              # ~1 degree grid after stride 4
LON1 = np.arange(0, 360, 1.0)


def region_slice(box):
    la0, la1, lo0, lo1 = box
    rows = np.where((LAT1 >= la0) & (LAT1 <= la1))[0]
    cols = np.where((LON1 >= lo0) & (LON1 <= lo1))[0]
    return rows, cols


# ---------------------------------------------------------------- download
_local = threading.local()


def _root():
    if not hasattr(_local, "r"):
        import fsspec, zarr
        _local.r = zarr.open_group(
            fsspec.get_mapper(ARCO, client_kwargs={"trust_env": True}), mode="r")
    return _local.r


def fetch_day(day):
    """Download one 12 UTC sample; keep only the two map regions."""
    fn = os.path.join(CACHE_DIR, f"{day:%Y%m%d}.npz")
    if os.path.exists(fn):
        return day, "cached"
    epoch = datetime.datetime(1900, 1, 1)
    ti = int((day - epoch).total_seconds() // 3600)
    for attempt in range(4):
        try:
            data = {}
            for short, var in VARS.items():
                # ARCO chunks are whole global fields, so a regional slice
                # still downloads the full chunk; stride 4 gives ~1 degree.
                field = _root()[var][ti, ::4, ::4].astype(np.float32)
                for reg, box in MAP_REGIONS.items():
                    rows, cols = region_slice(box)
                    data[f"{reg}_{short}"] = field[np.ix_(rows, cols)]
            np.savez_compressed(fn, **data)
            return day, "ok"
        except Exception as exc:                       # retry transient proxy errors
            if attempt == 3:
                return day, f"FAIL {type(exc).__name__}: {exc}"
            time.sleep(5 * (attempt + 1))


def load_data():
    os.makedirs(CACHE_DIR, exist_ok=True)
    missing = [d for d in SAMPLE_DAYS
               if not os.path.exists(os.path.join(CACHE_DIR, f"{d:%Y%m%d}.npz"))]
    if missing:
        print(f"Downloading {len(missing)} sampled days from ARCO-ERA5 ...")
        done = 0
        with ThreadPoolExecutor(max_workers=16) as pool:
            futures = {pool.submit(fetch_day, d): d for d in missing}
            for fut in as_completed(futures):
                day, status = fut.result()
                done += 1
                if status not in ("ok", "cached") or done % 20 == 0:
                    print(f"  {done}/{len(missing)} {day:%Y-%m-%d} {status}", flush=True)
    # Assemble the combined cache (also the file a reader can inspect).
    arrays, coords = {}, {"time": np.array(SAMPLE_DAYS, dtype="datetime64[ns]")}
    for reg, box in MAP_REGIONS.items():
        rows, cols = region_slice(box)
        coords[f"{reg}_lat"] = LAT1[rows]
        coords[f"{reg}_lon"] = LON1[cols]
        for short in VARS:
            arrays[f"{reg}_{short}"] = (
                ("time", f"{reg}_lat", f"{reg}_lon"),
                np.stack([np.load(os.path.join(CACHE_DIR, f"{d:%Y%m%d}.npz"))[f"{reg}_{short}"]
                          for d in SAMPLE_DAYS]))
    ds = xr.Dataset(arrays, coords=coords, attrs={
        "source": "ARCO-ERA5 vertical integral of water vapour flux + total precipitation",
        "sampling": "12 UTC every 3rd day of 2024 (122 samples), ~1 degree grid",
        "note": "Regional extract; download cache, not committed to the repository"})
    ds.to_netcdf(COMBINED)
    return ds


# ---------------------------------------------------------------- statistics
def coastal_series(ds, reg):
    """Daily coastal-box series: exceedance fraction, IVT stats, precipitation."""
    lat = ds[f"{reg}_lat"].values
    lon = ds[f"{reg}_lon"].values
    la0, la1, lo0, lo1 = COAST_BOXES[reg]
    rows = np.where((lat >= la0) & (lat <= la1))[0]
    cols = np.where((lon >= lo0) & (lon <= lo1))[0]
    u = ds[f"{reg}_uflux"].values[:, rows][:, :, cols].astype(float)
    v = ds[f"{reg}_vflux"].values[:, rows][:, :, cols].astype(float)
    tp = ds[f"{reg}_tp"].values[:, rows][:, :, cols].astype(float) * 1000.0  # m -> mm
    ivt = np.hypot(u, v)
    w = np.cos(np.deg2rad(lat[rows]))[:, None] * np.ones((1, len(cols)))
    w = w / w.sum()
    return {
        "ivt": ivt,
        "f250": ((ivt > THRESHOLD) * w[None]).sum(axis=(1, 2)),
        "ivt_mean": (ivt * w[None]).sum(axis=(1, 2)),
        "ivt_max": ivt.max(axis=(1, 2)),
        # ERA5 total_precipitation here is the 1-hour accumulation ending
        # 12 UTC (mm), sampled -- not a daily total.
        "tp_mean": (tp * w[None]).sum(axis=(1, 2)),
        "u_mean": (u * w[None]).sum(axis=(1, 2)),
        "v_mean": (v * w[None]).sum(axis=(1, 2)),
    }


def summarise(reg, s, months):
    landfall = s["f250"] >= LANDFALL_FRACTION
    days_in_month = [31, 29, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]  # 2024 leap year
    monthly = {}
    for m in range(1, 13):
        sel = months == m
        monthly[f"{m:02d}"] = {
            "samples": int(sel.sum()),
            "landfall_samples": int(landfall[sel].sum()),
            "estimated_landfall_days": float(landfall[sel].mean() * days_in_month[m - 1]),
            "mean_exceedance_fraction": float(s["f250"][sel].mean()),
            "mean_ivt_kg_m_s": float(s["ivt_mean"][sel].mean()),
        }
    seasons = {}
    for name, ms in [("DJF", [12, 1, 2]), ("MAM", [3, 4, 5]),
                     ("JJA", [6, 7, 8]), ("SON", [9, 10, 11])]:
        sel = np.isin(months, ms)
        seasons[name] = {"landfall_fraction_of_samples": float(landfall[sel].mean()),
                         "mean_exceedance_fraction": float(s["f250"][sel].mean()),
                         "mean_ivt_kg_m_s": float(s["ivt_mean"][sel].mean())}
    i_strong = int(np.argmax(s["ivt_mean"]))
    i_max = int(np.argmax(s["ivt_max"]))
    peak_month = max(monthly, key=lambda k: monthly[k]["estimated_landfall_days"])
    tp_total = s["tp_mean"].sum()
    return {
        "coastal_box_lat_lon": {"lat": list(COAST_BOXES[reg][:2]),
                                "lon_0_360": list(COAST_BOXES[reg][2:])},
        "samples": int(len(landfall)),
        "landfall_proxy_days_sampled": int(landfall.sum()),
        "landfall_fraction_of_samples": float(landfall.mean()),
        "estimated_landfall_days_2024": float(landfall.mean() * 366),
        "sensitivity_sampled_days": {
            "f250>=0.10": int((s["f250"] >= 0.10).sum()),
            "f250>=0.25": int((s["f250"] >= 0.25).sum()),
            "f250>=0.50": int((s["f250"] >= 0.50).sum()),
            "any_gridpoint_above_250": int((s["ivt_max"] > THRESHOLD).sum()),
        },
        "monthly": monthly,
        "peak_month_by_estimated_landfall_days": int(peak_month),
        "seasons_calendar_2024": seasons,
        "strongest_sampled_day_by_box_mean_ivt": {
            "date": f"{SAMPLE_DAYS[i_strong]:%Y-%m-%d}",
            "box_mean_ivt_kg_m_s": float(s["ivt_mean"][i_strong]),
            "box_max_ivt_kg_m_s": float(s["ivt_max"][i_strong]),
            "exceedance_fraction": float(s["f250"][i_strong]),
            "mean_uflux_kg_m_s": float(s["u_mean"][i_strong]),
            "mean_vflux_kg_m_s": float(s["v_mean"][i_strong]),
        },
        "largest_gridpoint_ivt_in_box": {
            "date": f"{SAMPLE_DAYS[i_max]:%Y-%m-%d}",
            "ivt_kg_m_s": float(s["ivt_max"][i_max]),
        },
        "ivt_intensity": {
            "daily_box_mean_percentiles_kg_m_s": {
                str(p): float(np.percentile(s["ivt_mean"], p)) for p in (10, 25, 50, 75, 90, 99)},
            "daily_box_max_median_kg_m_s": float(np.median(s["ivt_max"])),
            "gridpoint_day_fraction_above_500": float((s["ivt"] > 500).mean()),
            "gridpoint_day_fraction_above_750": float((s["ivt"] > 750).mean()),
            "mean_ivt_on_landfall_days_kg_m_s": float(s["ivt_mean"][landfall].mean()),
            "mean_ivt_on_other_days_kg_m_s": float(s["ivt_mean"][~landfall].mean()),
        },
        "precipitation_12utc_1h_sample": {
            "mean_mm_per_sampled_hour": float(s["tp_mean"].mean()),
            "mean_on_landfall_days_mm": float(s["tp_mean"][landfall].mean()),
            "mean_on_other_days_mm": float(s["tp_mean"][~landfall].mean()),
            "ratio_landfall_to_other": float(s["tp_mean"][landfall].mean()
                                             / s["tp_mean"][~landfall].mean()),
            "share_of_sampled_precipitation_on_landfall_days":
                float(s["tp_mean"][landfall].sum() / tp_total),
        },
    }


# ---------------------------------------------------------------- figures
def fig1_maps(ds):
    cmap = LinearSegmentedColormap.from_list(
        "ivt_freq", ["#eef4f2", "#9fc8c0", "#0e6e6e", "#e0a458", "#c2512c", "#7a2d16"])
    panels = [("na", -130, "(a) North America west coast",
               [(-120, 35.5, "California"), (-131, 47, "Pacific\nNorthwest"),
                (-152, 58, "Gulf of\nAlaska")]),
              ("ea", 122.5, "(b) East Asia coast",
               [(122, 29, "East China\nSea"), (141, 40, "Japan"),
                (112, 22, "South China")])]
    fig = plt.figure(figsize=(12, 4.9))
    gs = fig.add_gridspec(1, 2, wspace=0.08)
    mesh = None
    for i, (reg, clon, title, labels) in enumerate(panels):
        lat = ds[f"{reg}_lat"].values
        lon = ds[f"{reg}_lon"].values
        lon180 = np.where(lon > 180, lon - 360, lon)
        ivt = np.hypot(ds[f"{reg}_uflux"].values.astype(float),
                       ds[f"{reg}_vflux"].values.astype(float))
        freq = (ivt > THRESHOLD).mean(axis=0) * 100.0        # % of sampled days
        freq = gaussian_filter(freq, sigma=0.9, mode="nearest")
        la0, la1, lo0, lo1 = MAP_REGIONS[reg]
        ax = fig.add_subplot(gs[0, i], projection=ccrs.Robinson(central_longitude=clon))
        ax.set_extent([lo0 - 360 if lo0 > 180 else lo0, lo1 - 360 if lo1 > 180 else lo1,
                       la0, la1], crs=ccrs.PlateCarree())
        mesh = ax.contourf(lon180, lat, np.clip(freq, 0, 60),
                           levels=np.linspace(0, 60, 25), transform=ccrs.PlateCarree(),
                           cmap=cmap, extend="max")
        ax.coastlines(linewidth=0.7, color="#333333")
        ax.add_feature(cfeature.BORDERS, linewidth=0.3, edgecolor="#666666")
        ax.gridlines(draw_labels=False, linewidth=0.3, color="#999999", alpha=0.5)
        # Coastal statistics box
        cla0, cla1, clo0, clo1 = COAST_BOXES[reg]
        clo0 = clo0 - 360 if clo0 > 180 else clo0
        clo1 = clo1 - 360 if clo1 > 180 else clo1
        ax.plot([clo0, clo1, clo1, clo0, clo0], [cla0, cla0, cla1, cla1, cla0],
                color="#111111", lw=1.6, transform=ccrs.PlateCarree())
        for x, y, txt in labels:
            ax.text(x, y, txt, transform=ccrs.PlateCarree(), fontsize=8.5,
                    ha="center", va="center", color="#222222",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.65))
        ax.set_title(title, loc="left", fontweight="bold")
    cax = fig.add_axes([0.912, 0.10, 0.014, 0.64])
    cb = fig.colorbar(mesh, cax=cax, ticks=[0, 10, 20, 30, 40, 50, 60])
    cb.set_label("Sampled days with IVT > 250 kg m$^{-1}$ s$^{-1}$ (%)")
    fig.suptitle("How often is the moisture transport at atmospheric-river strength?\n"
                 "ERA5 IVT, 12 UTC every 3rd day of 2024 (122 samples); "
                 "black box = coastal statistics region",
                 fontsize=12.5, fontweight="bold", x=0.015, y=0.99, ha="left", va="top")
    fig.subplots_adjust(top=0.79, bottom=0.03, left=0.015, right=0.90)
    fig.savefig(os.path.join(HERE, "figures", "fig1_ivt_exceedance_frequency.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)


def fig2_seasonal(stats):
    months = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
              "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    fig, ax = plt.subplots(figsize=(10.5, 5.2))
    x = np.arange(12)
    for j, (reg, color) in enumerate([("na", C_NA), ("ea", C_EA)]):
        vals = [stats[reg]["monthly"][f"{m:02d}"]["estimated_landfall_days"]
                for m in range(1, 13)]
        bars = ax.bar(x + (j - 0.5) * 0.38, vals, 0.38, color=color,
                      label=f"{REGION_NAMES[reg]} "
                            f"(~{stats[reg]['estimated_landfall_days_2024']:.0f} days in 2024)")
        for xi, val in zip(x + (j - 0.5) * 0.38, vals):
            ax.text(xi, val + 0.5, f"{val:.0f}", ha="center", fontsize=8.5,
                    fontweight="bold", color=color)
    ax.set_xticks(x); ax.set_xticklabels(months)
    ax.set_ylabel("Estimated landfall-proxy days in month")
    ax.set_ylim(0, max(32, ax.get_ylim()[1] * 1.12))
    ax.set_title("Opposite seasons: winter landfalls in North America, "
                 "summer moisture surges in East Asia\n"
                 "landfall-proxy day = IVT > 250 kg m$^{-1}$ s$^{-1}$ over "
                 "≥25% of the coastal box (ERA5 2024, every-3rd-day samples scaled up)",
                 fontweight="bold", loc="left", fontsize=11.5)
    ax.grid(axis="y", alpha=0.25); ax.legend(frameon=False, loc="upper center")
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    fig.savefig(os.path.join(HERE, "figures", "fig2_monthly_landfall_days.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)


def fig3_series_and_intensity(series, stats):
    dates = np.array(SAMPLE_DAYS, dtype="datetime64[ns]")
    fig, axes = plt.subplots(2, 1, figsize=(10.5, 6.4), sharex=False,
                             gridspec_kw={"hspace": 0.35})
    ax = axes[0]
    for reg, color in [("na", C_NA), ("ea", C_EA)]:
        f = series[reg]["f250"] * 100
        ax.plot(dates, f, color=color, lw=1.6, marker="o", ms=3,
                label=REGION_NAMES[reg])
        ax.fill_between(dates, f, color=color, alpha=0.12, lw=0)
        i = int(np.argmax(series[reg]["ivt_mean"]))
        dy = 12 if reg == "na" else -42
        ax.annotate(f"strongest sample\n{SAMPLE_DAYS[i]:%d %b}: box-mean IVT "
                    f"{series[reg]['ivt_mean'][i]:.0f}",
                    xy=(dates[i], f[i]), xytext=(10, dy), textcoords="offset points",
                    fontsize=8.5, color=color, fontweight="bold",
                    bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.75),
                    arrowprops=dict(arrowstyle="-", lw=0.8, color=color))
    ax.axhline(LANDFALL_FRACTION * 100, color="#888888", lw=1, ls="--")
    ax.text(dates[2], LANDFALL_FRACTION * 100 + 2, "landfall-proxy threshold (25% of box)",
            fontsize=8.5, color="#555555")
    ax.set_ylabel("Coastal box with IVT > 250\nkg m$^{-1}$ s$^{-1}$ (%)")
    ax.set_title("Sampled landfall episodes through 2024 (12 UTC, every 3rd day)",
                 fontweight="bold", loc="left")
    ax.grid(alpha=0.25); ax.legend(frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0.18, 1.02))
    ax.set_ylim(0, 118)

    ax = axes[1]
    bins = np.arange(0, 1051, 50)
    for reg, color in [("na", C_NA), ("ea", C_EA)]:
        vals = series[reg]["ivt_mean"]
        ax.hist(vals, bins=bins, color=color, alpha=0.55, edgecolor="white",
                label=f"{REGION_NAMES[reg]} (median {np.median(vals):.0f})")
        ax.axvline(np.median(vals), color=color, lw=2, ymax=0.94)
    ax.axvline(THRESHOLD, color="#333333", lw=1.2, ls="--")
    ax.set_ylim(0, 62)
    ax.text(THRESHOLD + 12, 54, "250 kg m$^{-1}$ s$^{-1}$\nAR threshold",
            fontsize=8.5, color="#333333")
    ax.set_xlabel("Daily coastal-box-mean IVT (kg m$^{-1}$ s$^{-1}$)")
    ax.set_ylabel("Sampled days")
    ax.set_title("Intensity distribution: East Asia's box-mean transport is "
                 "systematically stronger", fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25); ax.legend(frameon=False)
    for ax_ in axes:
        for spine in ("top", "right"):
            ax_.spines[spine].set_visible(False)
    fig.savefig(os.path.join(HERE, "figures", "fig3_landfall_series_intensity.png"),
                dpi=220, bbox_inches="tight")
    plt.close(fig)


def main():
    os.makedirs(os.path.join(HERE, "figures"), exist_ok=True)
    ds = load_data()
    months = np.array([d.month for d in SAMPLE_DAYS])
    series = {reg: coastal_series(ds, reg) for reg in MAP_REGIONS}
    stats = {
        "sampling": ("ERA5 IVT (vertical integral of eastward/northward water vapour "
                     "flux) + total precipitation, ARCO-ERA5, 12 UTC every 3rd day "
                     "of 2024 (122 samples, 2024-01-01 to 2024-12-29), ~1 degree grid; "
                     "daily sampling reduced because each ARCO hour is one global "
                     "chunk (~8 MB for 3 variables, ~2.9 GB for 366 days)"),
        "definition": ("landfall-proxy day: >=25% of coastal-box area (cos-lat "
                       "weighted) with IVT > 250 kg/m/s; threshold-only detector, "
                       "no AR geometry criteria; annual/monthly days are sampled "
                       "fractions scaled to the calendar period"),
    }
    for reg in MAP_REGIONS:
        stats[reg] = summarise(reg, series[reg], months)
    with open(os.path.join(HERE, "data", "stats.json"), "w") as fh:
        json.dump(stats, fh, indent=2)
    print(json.dumps(stats, indent=2))
    fig1_maps(ds)
    fig2_seasonal(stats)
    fig3_series_and_intensity(series, stats)
    print("Figures written to", os.path.join(HERE, "figures"))


if __name__ == "__main__":
    main()

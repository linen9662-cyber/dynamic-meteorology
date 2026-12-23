#!/usr/bin/env python3
"""Arctic amplification and sea ice, 1979-2024 (ERA5 + NSIDC).

How much faster is the Arctic warming than the globe, in which season, and
how does that track the loss of Arctic sea ice? ERA5 2 m temperature is
sampled from the public ARCO-ERA5 zarr on the 15th of Jan/Apr/Jul/Oct at
12 UTC each year 1979-2024 on a ~2 degree grid (a seasonal snapshot sample,
not full monthly means); area-weighted means give Arctic (>66.5N) and global
series. NSIDC Sea Ice Index monthly extent (G02135 v4) is downloaded as CSV.

Usage: python analysis.py   (downloads and caches data/era5_t2m.nc, data/nsidc_extent.csv)
Requires: numpy, xarray, netCDF4, matplotlib, scipy, zarr v2, fsspec.
"""
import datetime, io, json, os, urllib.request
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np, xarray as xr
from scipy import stats as st

HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, "data", "era5_t2m.nc")
NSIDC_CACHE = os.path.join(HERE, "data", "nsidc_extent.csv")
ARCO = "https://storage.googleapis.com/gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
YEARS = list(range(1979, 2025)); MONTHS = [1, 4, 7, 10]; STRIDE = 8   # ~2 degree
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10,
                     "axes.titlesize": 11, "axes.labelsize": 10})
CARCTIC, CGLOBAL, CICE = "#c2512c", "#0e6e6e", "#38618c"

def load_t2m():
    if os.path.exists(CACHE):
        print("Using cached", CACHE); return xr.open_dataset(CACHE)
    import fsspec, zarr
    root = zarr.open_group(fsspec.get_mapper(ARCO, client_kwargs={"trust_env": True}), mode="r")
    epoch = datetime.datetime(1900, 1, 1); times, fields = [], []
    for y in YEARS:
        for m in MONTHS:
            t = datetime.datetime(y, m, 15, 12)
            ti = int((t - epoch).total_seconds() // 3600)
            fields.append(root["2m_temperature"][ti, ::STRIDE, ::STRIDE].astype(np.float32))
            times.append(t)
        print("fetched", y)
    ds = xr.Dataset({"t2m": (("time", "latitude", "longitude"), np.stack(fields))},
                    coords={"time": np.array(times, dtype="datetime64[ns]"),
                            "latitude": root["latitude"][::STRIDE].astype(float),
                            "longitude": root["longitude"][::STRIDE].astype(float)},
                    attrs={"source": "ARCO-ERA5 2m temperature",
                           "sampling": "15th of Jan/Apr/Jul/Oct 12UTC, 1979-2024, ~2deg"})
    os.makedirs(os.path.dirname(CACHE), exist_ok=True); ds.to_netcdf(CACHE)
    return ds

def load_nsidc():
    """NSIDC Sea Ice Index v4 monthly extent, one CSV per calendar month."""
    if os.path.exists(NSIDC_CACHE):
        rows = np.loadtxt(NSIDC_CACHE, delimiter=",", skiprows=1)
        return rows[:, 0].astype(int), rows[:, 1].astype(int), rows[:, 2]
    base = "https://noaadata.apps.nsidc.org/NOAA/G02135/north/monthly/data/"
    out = []
    for m in range(1, 13):
        url = f"{base}N_{m:02d}_extent_v4.0.csv"
        print("downloading", url)
        text = urllib.request.urlopen(url, timeout=60).read().decode()
        for line in text.splitlines()[1:]:
            parts = [p.strip() for p in line.split(",")]
            if len(parts) >= 5 and parts[0].isdigit():
                ext = float(parts[4])
                if 0 < ext < 30:  # drop -9999 missing codes
                    out.append((int(parts[0]), int(parts[1]), ext))
    out = np.array(sorted(out), dtype=float)
    os.makedirs(os.path.dirname(NSIDC_CACHE), exist_ok=True)
    np.savetxt(NSIDC_CACHE, out, delimiter=",", header="year,month,extent_million_km2",
               comments="", fmt=["%d", "%d", "%.3f"])
    return out[:, 0].astype(int), out[:, 1].astype(int), out[:, 2]

def trend(x, y):
    r = st.linregress(x, y)
    return {"per_decade": float(r.slope * 10), "p": float(r.pvalue), "r": float(r.rvalue)}

def main():
    ds = load_t2m(); lat = ds.latitude.values
    t2m = ds.t2m.values.astype(float) - 273.15
    years = ds.time.dt.year.values; months = ds.time.dt.month.values
    w = np.cos(np.deg2rad(lat)); w = w / w.sum()
    glob = (t2m.mean(axis=2) * w[None, :]).sum(axis=1)
    sel_arc = lat > 66.5; wa = np.cos(np.deg2rad(lat[sel_arc])); wa = wa / wa.sum()
    arc = (t2m[:, sel_arc].mean(axis=2) * wa[None, :]).sum(axis=1)

    def annual(series, ms=None):
        ys, vals = [], []
        for y in YEARS:
            m = years == y
            if ms: m &= np.isin(months, ms)
            ys.append(y); vals.append(series[m].mean())
        return np.array(ys), np.array(vals)

    stats = {"sampling": "ERA5 t2m snapshots 15th Jan/Apr/Jul/Oct 12UTC, ~2deg; Arctic >66.5N",
             "seasons": {}}
    series = {}
    for name, ms in [("annual(4 snapshots)", None), ("Jan", [1]), ("Apr", [4]),
                     ("Jul", [7]), ("Oct", [10])]:
        yg, vg = annual(glob, ms); ya, va = annual(arc, ms)
        tg, ta = trend(yg, vg), trend(ya, va)
        stats["seasons"][name] = {"global_trend_K_per_decade": tg,
                                  "arctic_trend_K_per_decade": ta,
                                  "amplification_ratio": ta["per_decade"] / tg["per_decade"]}
        series[name] = (yg, vg - vg[yg <= 2010].mean(), va - va[ya <= 2010].mean())

    iy, im, ext = load_nsidc()
    stats["nsidc"] = {}
    ice_annual = {}
    for name, ms in [("annual", list(range(1, 13))), ("Sep", [9]), ("Mar", [3])]:
        ys, vals = [], []
        for y in YEARS:
            m = (iy == y) & np.isin(im, ms)
            if m.sum() == len(ms):
                ys.append(y); vals.append(ext[m].mean())
        ys, vals = np.array(ys), np.array(vals); ice_annual[name] = (ys, vals)
        stats["nsidc"][name] = {"trend_million_km2_per_decade": trend(ys, vals),
                                "first_year": int(ys[0]), "last_year": int(ys[-1]),
                                "mean_first_decade": float(vals[ys <= 1988].mean()),
                                "mean_last_decade": float(vals[ys >= 2015].mean())}
    # Correlation: annual Arctic temperature anomaly vs annual ice extent (+ lags)
    yg, _, va_anom = series["annual(4 snapshots)"]
    yi, vi = ice_annual["annual"]
    common = np.intersect1d(yg, yi)
    a = va_anom[np.isin(yg, common)]; b = vi[np.isin(yi, common)]
    stats["corr_arcticT_vs_iceextent"] = {}
    for lag in (0, 1, 2):
        r = st.pearsonr(a[:len(a) - lag] if lag else a, b[lag:] if lag else b)
        stats["corr_arcticT_vs_iceextent"][f"ice_lags_T_by_{lag}yr"] = {
            "r": float(r[0]), "p": float(r[1])}
    # Detrended correlation (year-to-year coupling beyond shared trend)
    ad = a - np.polyval(np.polyfit(common, a, 1), common)
    bd = b - np.polyval(np.polyfit(common, b, 1), common)
    r = st.pearsonr(ad, bd)
    stats["corr_detrended"] = {"r": float(r[0]), "p": float(r[1])}

    os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
    json.dump(stats, open(os.path.join(HERE, "data", "stats.json"), "w"), indent=2)
    print(json.dumps(stats, indent=2))

    # ---- Fig 1: temperature anomalies ----
    yg, vg, va = series["annual(4 snapshots)"]
    fig, ax = plt.subplots(figsize=(10, 5.2))
    ax.plot(yg, va, "o-", color=CARCTIC, lw=2.2, ms=4,
            label=f"Arctic >66.5°N ({stats['seasons']['annual(4 snapshots)']['arctic_trend_K_per_decade']['per_decade']:.2f} K/decade)")
    ax.plot(yg, vg, "o-", color=CGLOBAL, lw=2.2, ms=4,
            label=f"Global ({stats['seasons']['annual(4 snapshots)']['global_trend_K_per_decade']['per_decade']:.2f} K/decade)")
    for yv, color in [(va, CARCTIC), (vg, CGLOBAL)]:
        ax.plot(yg, np.polyval(np.polyfit(yg, yv, 1), yg), color=color, lw=1, ls="--", alpha=0.7)
    ax.axhline(0, color="#888888", lw=0.8)
    ax.set_xlabel("Year"); ax.set_ylabel("2 m temperature anomaly vs 1979–2010 (K)")
    ax.set_title("Arctic amplification in ERA5, 1979–2024 (seasonal snapshots)",
                 fontweight="bold", loc="left")
    ax.grid(alpha=0.25); ax.legend(frameon=False)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.savefig(os.path.join(HERE, "figures", "fig1_temperature_anomalies.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 2: seasonal amplification ----
    names = ["Jan", "Apr", "Jul", "Oct"]
    fig, ax = plt.subplots(figsize=(9.5, 5))
    x = np.arange(len(names)); wdt = 0.36
    for j, (key, color, lab) in enumerate([("global_trend_K_per_decade", CGLOBAL, "global"),
                                           ("arctic_trend_K_per_decade", CARCTIC, "Arctic >66.5°N")]):
        vals = [stats["seasons"][n][key]["per_decade"] for n in names]
        ax.bar(x + (j - 0.5) * wdt, vals, wdt, color=color, label=lab)
        for xi, val in zip(x + (j - 0.5) * wdt, vals):
            ax.text(xi, val + 0.03, f"{val:.2f}", ha="center", fontsize=9, fontweight="bold")
    for xi, n in zip(x, names):
        ax.text(xi, max(stats["seasons"][n]["arctic_trend_K_per_decade"]["per_decade"],
                        stats["seasons"][n]["global_trend_K_per_decade"]["per_decade"]) + 0.28,
                f"×{stats['seasons'][n]['amplification_ratio']:.1f}", ha="center",
                fontsize=11, fontweight="bold", color="#333333")
    ax.set_xticks(x); ax.set_xticklabels(names)
    ax.set_ylabel("Warming trend (K/decade)"); ax.set_ylim(0, 1.6)
    ax.set_title("Seasonal warming trends and amplification ratio (ERA5, 1979–2024)",
                 fontweight="bold", loc="left")
    ax.grid(axis="y", alpha=0.25); ax.legend(frameon=False)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.savefig(os.path.join(HERE, "figures", "fig2_seasonal_amplification.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)

    # ---- Fig 3: sea ice extent ----
    fig, axes = plt.subplots(2, 1, figsize=(10, 6))
    for name, color in [("Mar", CICE), ("Sep", CARCTIC), ("annual", "#666666")]:
        ys, vals = ice_annual[name]
        axes[0].plot(ys, vals, "o-", color=color, lw=1.8, ms=3.5,
                     label=f"{name} ({stats['nsidc'][name]['trend_million_km2_per_decade']['per_decade']:.2f} M km²/decade)")
    axes[0].set_ylabel("Sea ice extent (million km²)")
    axes[0].set_title("Arctic sea ice extent (NSIDC Sea Ice Index v4), 1979–2024",
                      fontweight="bold", loc="left")
    axes[0].grid(alpha=0.25); axes[0].legend(frameon=False, ncol=3, fontsize=9)
    axes[1].scatter(a, b, c=common, cmap="YlOrRd", edgecolor="#333333", s=55)
    axes[1].plot(a, np.polyval(np.polyfit(a, b, 1), a), color=CICE, lw=1.6, ls="--")
    axes[1].set_xlabel("Arctic temperature anomaly (K, ERA5 snapshots)")
    axes[1].set_ylabel("Annual ice extent (million km²)")
    axes[1].set_title(f"Warmer Arctic, less ice: r = {stats['corr_arcticT_vs_iceextent']['ice_lags_T_by_0yr']['r']:.2f} "
                      f"(detrended r = {stats['corr_detrended']['r']:.2f})",
                      fontweight="bold", loc="left", fontsize=11)
    axes[1].grid(alpha=0.25)
    for ax in axes:
        for s in ("top", "right"): ax.spines[s].set_visible(False)
    fig.savefig(os.path.join(HERE, "figures", "fig3_sea_ice.png"), dpi=220, bbox_inches="tight")
    plt.close(fig)
    print("done")

if __name__ == "__main__":
    main()

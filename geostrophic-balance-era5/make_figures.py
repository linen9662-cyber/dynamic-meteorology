"""Redraw publication-quality figures from the cached ERA5 subset.

Reads data/era5_subset.nc, recomputes the ageostrophic fraction, and writes
figures/fig1..fig3. Style: Robinson projection with coastlines, smoothed
median field, colourbar outside the axes, restrained palette.
"""
import numpy as np
import xarray as xr
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature
from scipy.ndimage import gaussian_filter

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 10,
    "axes.titlesize": 11, "axes.labelsize": 10,
    "xtick.labelsize": 9, "ytick.labelsize": 9,
})

BASE = "workspace/goals/goal/files/geostrophic-balance-era5"
ds = xr.open_dataset(f"{BASE}/data/era5_subset.nc")
lat = ds.latitude.values            # 90 .. -90
lon = ds.longitude.values           # 0 .. 359
u = ds.u.values.astype(float)       # (time, level, lat, lon)
v = ds.v.values.astype(float)
Z = ds.z.values.astype(float) / 9.80665

g, Omega, a = 9.80665, 7.2921159e-5, 6.371e6
phi = np.deg2rad(lat)
f = 2 * Omega * np.sin(phi)
dphi = np.deg2rad(np.abs(lat[1] - lat[0]))
dlambda = np.deg2rad(lon[1] - lon[0])

# Geostrophic wind from spherical gradients of Z (central differences,
# periodic in longitude)
dZdy = np.gradient(Z, axis=2) / (a * dphi) * -1.0   # lat axis runs north->south
dZdx = (np.roll(Z, -1, axis=3) - np.roll(Z, 1, axis=3)) / (2 * a * np.cos(phi)[None, None, :, None] * dlambda)
with np.errstate(divide="ignore", invalid="ignore"):
    ug = -(g / f)[None, None, :, None] * dZdy
    vg = (g / f)[None, None, :, None] * dZdx
speed = np.hypot(u, v)
frac = np.hypot(u - ug, v - vg) / speed
frac[:, :, np.abs(lat) < 5, :] = np.nan
frac[speed < 2] = np.nan

median = np.nanmedian(frac, axis=0)          # (level, lat, lon); level 0=850, 1=500
lon180 = np.where(lon > 180, lon - 360, lon)
order = np.argsort(lon180)
lon180 = lon180[order]

def smooth(field, sigma=1.1):
    filled = np.where(np.isfinite(field), field, np.nanmedian(field))
    out = gaussian_filter(filled, sigma, mode=("nearest", "wrap"))
    out[~np.isfinite(field)] = np.nan
    return out

# ---------------- Fig 1: global maps ----------------
fig = plt.figure(figsize=(11, 6.4))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 0.035], hspace=0.18, wspace=0.06)
cmap = plt.get_cmap("YlOrRd").copy()
cmap.set_bad("#d9d9d9")
for i, (lev, label) in enumerate([(0, "850 hPa — boundary layer"),
                                  (1, "500 hPa — free troposphere")]):
    ax = fig.add_subplot(gs[i, 0], projection=ccrs.Robinson(central_longitude=0))
    field = smooth(median[lev][:, order])
    ax.set_facecolor("#d9d9d9")
    mesh = ax.contourf(lon180, lat, np.clip(field, 0, 0.6),
                       levels=np.linspace(0, 0.6, 25), transform=ccrs.PlateCarree(),
                       cmap=cmap, extend="max")
    ax.coastlines(linewidth=0.55, color="#333333")
    ax.add_feature(cfeature.BORDERS, linewidth=0.25, edgecolor="#666666")
    gl = ax.gridlines(draw_labels=False, linewidth=0.3, color="#999999", alpha=0.5)
    ax.set_title(f"({chr(97+i)}) {label}", loc="left", fontweight="bold")
    if i == 0:
        for x, y, txt, dx, dy in [(85, 33, "Tibetan Plateau", 18, 14),
                                  (-72, -25, "Andes", -52, -6),
                                  (40, -52, "Southern Ocean:\nmost geostrophic", 6, -26)]:
            ax.annotate(txt, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
                        transform=ccrs.PlateCarree(), fontsize=8.5,
                        arrowprops=dict(arrowstyle="-", lw=0.7, color="#333333"))
cax = fig.add_subplot(gs[:, 1])
cb = fig.colorbar(mesh, cax=cax, ticks=[0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6])
cb.set_label(r"Ageostrophic fraction $|V_a|/|V|$ (median, capped at 0.6)")
fig.suptitle("How geostrophic is the real atmosphere?  ERA5, 12 sample times in 2024\n"
             "grey band: |lat| < 5°, geostrophy not defined", fontsize=12.5, fontweight="bold")
fig.savefig(f"{BASE}/figures/fig1_ageostrophic_fraction_map.png", dpi=220, bbox_inches="tight")
plt.close(fig)

# ---------------- Fig 2: zonal profile ----------------
months = ds.time.dt.month.values
fig, ax = plt.subplots(figsize=(10, 5.2))
for lev, color, name in [(0, "#c2512c", "850 hPa"), (1, "#0e6e6e", "500 hPa")]:
    annual = np.nanmedian(frac[:, lev], axis=(0, 2))
    q25 = np.nanpercentile(frac[:, lev], 25, axis=(0, 2))
    q75 = np.nanpercentile(frac[:, lev], 75, axis=(0, 2))
    ax.fill_between(lat, q25, q75, color=color, alpha=0.16, lw=0)
    ax.plot(lat, annual, color=color, lw=2.2, label=f"{name} (annual median, IQR shaded)")
    for sel, ls, lab in [(np.isin(months, [12, 1, 2]), "--", "DJF"),
                         (np.isin(months, [6, 7, 8]), ":", "JJA")]:
        ax.plot(lat, np.nanmedian(frac[sel, lev], axis=(0, 2)),
                color=color, lw=1.1, ls=ls, alpha=0.75, label=f"{name} {lab}")
ax.axvspan(-5, 5, color="#cccccc", alpha=0.6)
ax.axhline(0.2, color="#888888", lw=0.8, ls="--")
ax.text(62, 0.215, "0.2 reference", fontsize=8.5, color="#666666")
ax.set_xlim(-85, 85); ax.set_ylim(0, 0.85)
ax.set_xlabel("Latitude (degrees)"); ax.set_ylabel(r"Median $|V_a|/|V|$")
ax.set_title("Ageostrophic fraction vs latitude (zonal median, ERA5 2024 samples)",
             fontweight="bold", loc="left")
ax.grid(alpha=0.25); ax.legend(frameon=False, fontsize=9, ncol=2, loc="upper center")
for spine in ["top", "right"]:
    ax.spines[spine].set_visible(False)
fig.savefig(f"{BASE}/figures/fig2_zonal_profile.png", dpi=220, bbox_inches="tight")
plt.close(fig)

# ---------------- Fig 3: latitude bands ----------------
bands = [("Tropics\n5–20°", 5, 20), ("Subtropics\n20–35°", 20, 35),
         ("Midlatitudes\n35–60°", 35, 60), ("High lat.\n60–85°", 60, 85)]
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.8), sharey=True)
for ax, hemi, sign in [(axes[0], "Northern Hemisphere", 1),
                       (axes[1], "Southern Hemisphere", -1)]:
    x = np.arange(len(bands)); w = 0.36
    for lev, color, name, off in [(0, "#c2512c", "850 hPa", -w/2),
                                  (1, "#0e6e6e", "500 hPa", w/2)]:
        meds, lo, hi = [], [], []
        for _, a0, a1 in bands:
            sel = (np.abs(lat) >= a0) & (np.abs(lat) < a1) & (np.sign(lat) == sign)
            vals = frac[:, lev][:, sel, :].ravel()
            vals = vals[np.isfinite(vals)]
            meds.append(np.median(vals))
            lo.append(np.median(vals) - np.percentile(vals, 25))
            hi.append(np.percentile(vals, 75) - np.median(vals))
        bars = ax.bar(x + off, meds, w, color=color, label=name,
                      yerr=[lo, hi], capsize=3, error_kw=dict(lw=1.1))
        for xi, m in zip(x + off, meds):
            ax.text(xi, m + 0.03, f"{m:.2f}", ha="center", fontsize=9, fontweight="bold")
    ax.set_xticks(x); ax.set_xticklabels([b[0] for b in bands], fontsize=9)
    ax.set_title(hemi, fontweight="bold")
    ax.set_ylim(0, 1.3); ax.grid(axis="y", alpha=0.25)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
axes[0].set_ylabel(r"Median $|V_a|/|V|$ (whiskers: IQR)")
axes[0].legend(frameon=False)
fig.suptitle("Ageostrophic fraction by latitude band (ERA5, 12 sample times in 2024)",
             fontweight="bold")
fig.savefig(f"{BASE}/figures/fig3_latitude_bands.png", dpi=220, bbox_inches="tight")
plt.close(fig)
print("figures redrawn")

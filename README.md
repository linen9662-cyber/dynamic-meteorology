# Dynamic Meteorology — Knowledge Framework & Data Analysis

**Lin Mo** · Atmospheric Science, Nanjing University of Information Science and Technology (NUIST)
Research interests: Arctic precipitation, cloud and precipitation physics, atmospheric dynamics.

🌐 Website: https://linen9662-cyber.github.io/dynamic-meteorology/

## What this is

A structured knowledge framework of dynamic meteorology — equations, scale analysis,
vortex dynamics, planetary boundary layer, atmospheric energetics, waves and stability —
built from my course notes and **reviewed line by line** (167 issues found and fixed in
the first full audit: sign errors in derivations, reversed conclusions, missing conditions).

On top of the framework, this repo will grow a **data-analysis layer**: using ERA5
reanalysis to test textbook theory against the real atmosphere.

## Contents

| Part | Status |
|---|---|
| Dynamic meteorology framework (knowledge map + 7 chapters, in Chinese; [English summary](FRAMEWORK_EN.md)) | ✅ Reviewed |
| 15 further subjects (atmospheric physics, numerical weather prediction, …) | 🔄 In review, released one by one |
| [ERA5 data validation #1: How geostrophic is the real atmosphere?](geostrophic-balance-era5/) | ✅ Done — midlatitude free troposphere is geostrophic to ~15–20% |
| [ERA5 data validation #2: Thermal wind vs the real wind shear](thermal-wind-era5/) | ✅ Done — shear magnitude right to 2%, vector to ~30% in midlatitudes |
| [ERA5 data validation #3: The Ekman spiral in the real atmosphere](ekman-spiral-era5/) | ✅ Done — real turning angle is 10–20°, not the textbook 45° |
| [ERA5 data validation #4: Arctic amplification and sea ice, 1979–2024](arctic-amplification-era5/) | ✅ Done — Arctic warming ×3.8 the global rate, peaking in October |
| [ERA5 data validation #5: Atmospheric-river landfalls, North America vs East Asia](atmospheric-rivers-era5/) | ✅ Done — winter landfalls (~33 days) vs summer monsoon surges (~183 days); a threshold-only detector counts the monsoon |
| [ERA5 data validation #6: The western Pacific subtropical high, 1979–2022](subtropical-high-era5/) | ✅ Done — 5880-gpm area more than doubled since the 1980s; westward reach increasing, ridge-latitude trend not robust |
| [ERA5 data validation #7: How fast do real Rossby waves actually move?](rossby-waves-era5/) | ✅ Done — synoptic waves match c = U − β/k² within ~1 m/s in winter, but long waves move at −2 m/s where theory says −18 to −23 m/s |

## Related work

- [arctic-precipitation-era5](https://github.com/linen9662-cyber/arctic-precipitation-era5) —
  Arctic precipitation 1979–2024 from ERA5: +9.9 mm/decade trend (p = 3×10⁻⁸), full reproducible pipeline.

---

# 动力气象 · 知识框架与数据分析

南京信息工程大学大气科学专业课的结构化笔记，由林默整理维护。动力气象一科（知识地图 + 七章）
已逐条审校公式与推导后上线；其余 15 科审校中，审校一科上线一科。后续将加入 ERA5 数据验证：
用真实数据检验教科书理论。笔记为个人学习整理，仅供学习交流，课程约定与通行说法不一致处已在文中注明。

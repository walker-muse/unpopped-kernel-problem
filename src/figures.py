#!/usr/bin/env python3
"""Figures generated from results files only."""
import csv, json, os
from math import exp
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(ROOT, "results", "summary.json")))
plt.rcParams.update({"font.size": 9, "figure.dpi": 200})

def psat_bar(t_c):
    T = np.asarray(t_c) + 273.15
    tc, pc = 647.096, 220.64
    tau = 1.0 - T / tc
    a = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]
    e = [1, 1.5, 3, 3.5, 4, 7.5]
    return pc * np.exp(tc / T * sum(ai * tau ** ei for ai, ei in zip(a, e)))

# Fig 1: saturation curve, rupture band, oven transition points
fig, ax = plt.subplots(figsize=(3.4, 2.6))
T = np.linspace(100, 220, 200)
ax.plot(T, psat_bar(T), lw=1.8, label="saturation pressure of water")
ax.axhline(S["p_abs_bar"], color="tab:red", ls="--", lw=1.2,
           label=f"model rupture pressure {S['p_abs_bar']:.1f} bar abs")
ax.axvspan(S["tc_mc_p5"], S["tc_mc_p95"], color="tab:red", alpha=0.12,
           label="model critical temperature, 5 to 95%")
for t, frac in [(170, 34), (180, 96)]:
    ax.plot([t], [psat_bar(t)], "ko", ms=5)
    ax.annotate(f"{frac}% popped\nat {t} C", (t, psat_bar(t)),
                textcoords="offset points", xytext=(-38, 8), fontsize=8)
ax.set_xlabel("kernel temperature (deg C)")
ax.set_ylabel("internal pressure (bar absolute)")
ax.set_title("Pressure vessel model against the oven transition")
ax.legend(fontsize=7, loc="upper left"); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig_pressure.pdf")); plt.close(fig)

# Fig 2: steam inventory against water present
moist = list(csv.DictReader(open(os.path.join(ROOT, "results", "moisture.csv"))))
fig, ax = plt.subplots(figsize=(3.4, 2.6))
m = [float(r["moisture"]) for r in moist]
ax.bar([str(int(x)) for x in m], [float(r["water_mg"]) for r in moist],
       color="tab:blue", alpha=0.75, label="water present in kernel")
ax.axhline(S["vap_full_mg"], color="tab:red", lw=1.8,
           label="steam needed if whole kernel were vapour")
ax.axhline(0.25 * S["vap_full_mg"], color="tab:red", ls=":", lw=1.4,
           label="steam needed at 25% free volume")
ax.set_yscale("log"); ax.set_ylim(0.05, 80)
ax.set_xlabel("kernel moisture (% wet basis)")
ax.set_ylabel("water mass per kernel (mg, log scale)")
ax.set_title("The inventory gap: present water against needed steam")
ax.legend(fontsize=7); ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig_inventory.pdf")); plt.close(fig)

# Fig 3: measured moisture response (independent data, not fitted)
fig, ax = plt.subplots(figsize=(3.4, 2.6))
ax.plot(m, [float(r["unpopped"]) for r in moist], "o-", color="tab:red",
        label="unpopped kernels (% by weight)")
ax.set_xlabel("kernel moisture at popping (% wet basis)")
ax.set_ylabel("unpopped kernels (% by weight)", color="tab:red")
ax.tick_params(axis="y", labelcolor="tab:red")
ax2 = ax.twinx()
ax2.plot(m, [float(r["volume"]) for r in moist], "s--", color="tab:blue",
         label="popping volume (cm3/g)")
ax2.set_ylabel("popping volume (cm$^3$/g)", color="tab:blue")
ax2.tick_params(axis="y", labelcolor="tab:blue")
ax.axvline(14, color="gray", ls=":", lw=1)
ax.set_title("Measured moisture response: wet side fails harder")
ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig_moisture.pdf")); plt.close(fig)

# Fig 4: leak rate against pinhole diameter
leak = list(csv.DictReader(open(os.path.join(ROOT, "results", "leak.csv"))))
fig, ax = plt.subplots(figsize=(3.4, 2.6))
d = np.linspace(2, 80, 200)
rate = S["flux_kg_m2_s"] * np.pi * (d * 1e-6) ** 2 / 4 * 1e6
ax.plot(d, rate, lw=1.8, label="choked leak at rupture pressure")
for r in leak:
    ax.plot([float(r["hole_um"])], [float(r["tolerable_mg_s"])], "ko", ms=4)
    ax.annotate(f"{r['heating_s']} s heat", (float(r["hole_um"]), float(r["tolerable_mg_s"])),
                textcoords="offset points", xytext=(4, 4), fontsize=8)
ax.set_yscale("log")
ax.set_xlabel("circular pinhole diameter (micrometres)")
ax.set_ylabel("steam leak rate (mg/s, log scale)")
ax.set_title("How small a crack defeats the kernel")
ax.legend(fontsize=8); ax.grid(alpha=0.3, which="both")
fig.tight_layout(); fig.savefig(os.path.join(ROOT, "figures", "fig_leak.pdf")); plt.close(fig)
print("figures done")

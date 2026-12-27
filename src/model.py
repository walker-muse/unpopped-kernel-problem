#!/usr/bin/env python3
"""Pressure-vessel, steam-inventory and leak model of an unpopped kernel.

Three estimands are kept separate throughout:
  A. the steam inventory needed to fill the kernel at rupture pressure,
  B. the rupture pressure and critical temperature of an intact hull,
  C. the pinhole size whose choked leak can defeat pressure build-up.
The measured moisture response in data/moisture_response.csv is not fitted;
it is used only as an independent check on what the inventory model can
and cannot explain.
"""
import csv, json, os
from math import pi, sqrt, log, exp
import numpy as np
from scipy.stats import norm

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
rng = np.random.default_rng(20261227)

# ---- sourced inputs (see results/claims.csv) ----
M_KERNEL = 172.0        # mg, mean
R_KERNEL = 3.1e-3       # m, mean radius
R_SD = 0.2e-3
T_HULL = 160e-6         # m, mean hull thickness
T_SD = 40e-6
SIGMA_C = 10e6          # Pa, approximate hull ultimate strength
P_AMB = 1.013           # bar
VG_180 = 0.194          # m3/kg, saturated vapour specific volume at 180 C
CP_WATER = 4.18         # kJ/kg/K
HFG_100 = 2257.0        # kJ/kg

def psat_bar(t_c):
    """Saturation pressure of water, Wagner equation (IAPWS form)."""
    T = t_c + 273.15
    tc, pc = 647.096, 220.64  # K, bar
    tau = 1.0 - T / tc
    a = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]
    e = [1, 1.5, 3, 3.5, 4, 7.5]
    return pc * exp(tc / T * sum(ai * tau ** ei for ai, ei in zip(a, e)))

def tsat_c(p_bar):
    lo, hi = 0.0, 370.0
    for _ in range(90):
        mid = (lo + hi) / 2
        if psat_bar(mid) < p_bar:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2

# ---- B: rupture pressure of a thin spherical shell, dp = 2 sigma t / R ----
dp_bar = 2 * SIGMA_C * T_HULL / R_KERNEL / 1e5          # gauge (differential)
p_abs_bar = dp_bar + P_AMB
t_crit = tsat_c(p_abs_bar)
# strength that would place the median critical temperature at the value
# implied by the oven transition (computed below)
oven = [(170.0, 17 / 50), (180.0, 48 / 50)]             # popped fractions
z1, z2 = norm.ppf(oven[0][1]), norm.ppf(oven[1][1])
oven_sd = (oven[1][0] - oven[0][0]) / (z2 - z1)
oven_mean = oven[0][0] - z1 * oven_sd
sigma_implied = (psat_bar(oven_mean) - P_AMB) * 1e5 * R_KERNEL / (2 * T_HULL) / 1e6

# Monte Carlo over hull geometry and an assumed strength spread.
N = 200_000
t_draw = rng.normal(T_HULL, T_SD, N)
t_draw = t_draw[t_draw > 30e-6]
n = len(t_draw)
r_draw = rng.normal(R_KERNEL, R_SD, n)
sig_draw = rng.lognormal(mean=log(SIGMA_C), sigma=0.30, size=n)  # assumed
p_draw = 2 * sig_draw * t_draw / r_draw / 1e5 + P_AMB
# invert saturation pressure on a subsample (exact bisection is slow)
sub = p_draw[::10]
tc_draw = np.array([tsat_c(p) for p in sub])
# geometry only, strength held at the sourced central value
p_geom = 2 * SIGMA_C * t_draw / r_draw / 1e5 + P_AMB
tc_geom = np.array([tsat_c(p) for p in p_geom[::10]])

def pct(a, q):
    return float(np.percentile(a, q))

# ---- A: steam inventory ----
vol = 4 / 3 * pi * R_KERNEL ** 3                        # m3
vap_full_mg = vol / VG_180 * 1e6                        # mg if whole kernel were steam
rows_inv = []
for f in [0.05, 0.10, 0.25, 0.50, 1.00]:
    mg = f * vap_full_mg
    rows_inv.append(dict(free_fraction=f, vapour_mg=mg,
                         moisture_pct=100 * mg / M_KERNEL))
moist_rows = []
with open(os.path.join(ROOT, "data", "moisture_response.csv")) as fh:
    for row in csv.DictReader(fh):
        m = float(row["moisture_pct_wet_basis"])
        water_mg = M_KERNEL * m / 100
        moist_rows.append(dict(
            moisture=m, water_mg=water_mg,
            ratio_to_full_vapour=water_mg / vap_full_mg,
            unpopped=float(row["unpopped_pct_by_weight"]),
            volume=float(row["popping_volume_cm3_per_g"])))
by_m = {r["moisture"]: r for r in moist_rows}

# flash evaporation on rupture: superheated liquid 180 -> 100 C
flash_frac = CP_WATER * 80 / HFG_100
flash_mg_14 = by_m[14.0]["water_mg"] * flash_frac
mass_loss_measured = 172.0 - 165.0

# ---- C: choked leak through a circular pinhole at rupture conditions ----
gamma, r_gas, t_k, cd = 1.3, 461.5, 453.15, 0.6
flux = cd * p_abs_bar * 1e5 * sqrt(
    gamma / (r_gas * t_k) * (2 / (gamma + 1)) ** ((gamma + 1) / (gamma - 1)))  # kg/m2/s
def hole_um_for_rate(mg_per_s):
    area = mg_per_s * 1e-6 / flux
    return sqrt(4 * area / pi) * 1e6
def leak_mg_per_s(d_um):
    return flux * pi * (d_um * 1e-6) ** 2 / 4 * 1e6
# a kernel that must keep most of its 24 mg for a heating time tau can
# tolerate an average loss of roughly half its water over tau
leak_rows = []
for tau in [30, 60, 120, 300]:
    rate = 0.5 * by_m[14.0]["water_mg"] / tau
    leak_rows.append(dict(heating_s=tau, tolerable_mg_s=rate,
                          hole_um=hole_um_for_rate(rate)))

# ---- rejected model: room-temperature water activity carried to 180 C ----
# yellow-corn equilibrium moisture table at about 16 C (moisture %wb, RH %)
emc = [(5.3, 10), (7.3, 20), (8.9, 30), (10.3, 40), (11.8, 50),
       (13.3, 60), (14.1, 65), (15.0, 70), (17.0, 80), (19.9, 90)]
aw_rows = []
for m in [10, 12, 14, 16, 18, 20]:
    aw = float(np.interp(m, [x[0] for x in emc], [x[1] for x in emc])) / 100
    aw_rows.append(dict(moisture=m, aw=aw, tc_activity=tsat_c(p_abs_bar / aw)))

# ---- stress cases for the critical temperature ----
stress = []
for name, sig, t, r in [
        ("strength 5 MPa", 5e6, T_HULL, R_KERNEL),
        ("strength 8 MPa", 8e6, T_HULL, R_KERNEL),
        ("central", SIGMA_C, T_HULL, R_KERNEL),
        ("strength 12 MPa", 12e6, T_HULL, R_KERNEL),
        ("strength 15 MPa", 15e6, T_HULL, R_KERNEL),
        ("hull 120 um", SIGMA_C, 120e-6, R_KERNEL),
        ("hull 200 um", SIGMA_C, 200e-6, R_KERNEL),
        ("radius 2.9 mm", SIGMA_C, T_HULL, 2.9e-3),
        ("radius 3.3 mm", SIGMA_C, T_HULL, 3.3e-3)]:
    p = 2 * sig * t / r / 1e5 + P_AMB
    stress.append(dict(case=name, p_abs_bar=p, tc=tsat_c(p)))

summary = dict(
    dp_bar=dp_bar, p_abs_bar=p_abs_bar, t_crit=t_crit,
    psat_170=psat_bar(170), psat_180=psat_bar(180),
    oven_mean=oven_mean, oven_sd=oven_sd, sigma_implied_mpa=sigma_implied,
    tc_mc_p5=pct(tc_draw, 5), tc_mc_p50=pct(tc_draw, 50), tc_mc_p95=pct(tc_draw, 95),
    tc_mc_frac_170=float(np.mean(tc_draw <= 170)),
    tc_mc_frac_180=float(np.mean(tc_draw <= 180)),
    tc_geom_p5=pct(tc_geom, 5), tc_geom_p50=pct(tc_geom, 50), tc_geom_p95=pct(tc_geom, 95),
    tc_geom_frac_180=float(np.mean(tc_geom <= 180)),
    kernel_vol_cm3=vol * 1e6, vap_full_mg=vap_full_mg,
    flash_frac=flash_frac, flash_mg_14=flash_mg_14,
    mass_loss_measured=mass_loss_measured,
    flux_kg_m2_s=flux,
    leak_10um=leak_mg_per_s(10), leak_20um=leak_mg_per_s(20),
    leak_50um=leak_mg_per_s(50),
    wet_dry_ratio_2pt=by_m[16.0]["unpopped"] / by_m[12.0]["unpopped"],
    wet_dry_ratio_4pt=by_m[18.0]["unpopped"] / by_m[10.0]["unpopped"],
    volume_ratio_10_14=by_m[10.0]["volume"] / by_m[14.0]["volume"],
    volume_ratio_20_14=by_m[20.0]["volume"] / by_m[14.0]["volume"],
)
os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)
with open(os.path.join(ROOT, "results", "summary.json"), "w") as fh:
    json.dump(summary, fh, indent=1)
for name, rows in [("inventory", rows_inv), ("moisture", moist_rows),
                   ("leak", leak_rows), ("activity_rejected", aw_rows),
                   ("stress", stress)]:
    with open(os.path.join(ROOT, "results", name + ".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

P = {
 "dp_bar": f"{dp_bar:.1f}", "p_abs_bar": f"{p_abs_bar:.1f}",
 "t_crit": f"{t_crit:.0f}", "psat_170": f"{psat_bar(170):.1f}",
 "psat_180": f"{psat_bar(180):.1f}",
 "oven_mean": f"{oven_mean:.0f}", "oven_sd": f"{oven_sd:.1f}",
 "sigma_implied": f"{sigma_implied:.1f}",
 "tc_p5": f"{pct(tc_draw,5):.0f}", "tc_p50": f"{pct(tc_draw,50):.0f}",
 "tc_p95": f"{pct(tc_draw,95):.0f}",
 "frac170": f"{100*np.mean(tc_draw<=170):.0f}",
 "frac180": f"{100*np.mean(tc_draw<=180):.0f}",
 "geom_p5": f"{pct(tc_geom,5):.0f}", "geom_p95": f"{pct(tc_geom,95):.0f}",
 "geom_frac180": f"{100*np.mean(tc_geom<=180):.0f}",
 "kernel_vol": f"{vol*1e6:.3f}", "vap_full": f"{vap_full_mg:.2f}",
 "vap_quarter": f"{0.25*vap_full_mg:.2f}",
 "moist_full": f"{100*vap_full_mg/M_KERNEL:.2f}",
 "moist_quarter": f"{100*0.25*vap_full_mg/M_KERNEL:.2f}",
 "water10": f"{by_m[10.0]['water_mg']:.0f}", "water14": f"{by_m[14.0]['water_mg']:.0f}",
 "ratio10": f"{by_m[10.0]['ratio_to_full_vapour']:.0f}",
 "ratio14": f"{by_m[14.0]['ratio_to_full_vapour']:.0f}",
 "unpopped10": f"{by_m[10.0]['unpopped']:.2f}", "unpopped12": f"{by_m[12.0]['unpopped']:.2f}",
 "unpopped14": f"{by_m[14.0]['unpopped']:.2f}", "unpopped16": f"{by_m[16.0]['unpopped']:.2f}",
 "unpopped18": f"{by_m[18.0]['unpopped']:.1f}", "unpopped20": f"{by_m[20.0]['unpopped']:.1f}",
 "vol10": f"{by_m[10.0]['volume']:.1f}", "vol14": f"{by_m[14.0]['volume']:.1f}",
 "vol20": f"{by_m[20.0]['volume']:.1f}",
 "wetdry2": f"{summary['wet_dry_ratio_2pt']:.1f}",
 "wetdry4": f"{summary['wet_dry_ratio_4pt']:.1f}",
 "flash_pct": f"{100*flash_frac:.0f}", "flash_mg": f"{flash_mg_14:.1f}",
 "mass_loss": f"{mass_loss_measured:.0f}",
 "leak10": f"{leak_mg_per_s(10):.2f}", "leak20": f"{leak_mg_per_s(20):.2f}",
 "leak50": f"{leak_mg_per_s(50):.1f}",
 "hole30": f"{leak_rows[0]['hole_um']:.0f}", "hole60": f"{leak_rows[1]['hole_um']:.0f}",
 "hole120": f"{leak_rows[2]['hole_um']:.0f}", "hole300": f"{leak_rows[3]['hole_um']:.0f}",
 "aw14": f"{aw_rows[2]['aw']:.2f}", "tc_aw14": f"{aw_rows[2]['tc_activity']:.0f}",
 "tc_aw10": f"{aw_rows[0]['tc_activity']:.0f}",
 "stress_sig5": f"{stress[0]['tc']:.0f}", "stress_sig15": f"{stress[4]['tc']:.0f}",
 "stress_t120": f"{stress[5]['tc']:.0f}", "stress_t200": f"{stress[6]['tc']:.0f}",
}
with open(os.path.join(ROOT, "results", "placeholders.json"), "w") as fh:
    json.dump(P, fh, indent=1)
print(json.dumps(summary, indent=1))

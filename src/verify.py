#!/usr/bin/env python3
"""Checker pass. Every check can fail; failures exit nonzero."""
import csv, json, os, re, sys
from math import pi, sqrt, exp

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
S = json.load(open(os.path.join(ROOT, "results", "summary.json")))
fails = []
def check(name, cond, detail=""):
    print(("PASS " if cond else "FAIL ") + name + (" " + detail if detail else ""))
    if not cond:
        fails.append(name)

# saturation equation against steam-table anchor points (independent values)
def psat_bar(t_c):
    T = t_c + 273.15; tc, pc = 647.096, 220.64; tau = 1 - T / tc
    a = [-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502]
    e = [1, 1.5, 3, 3.5, 4, 7.5]
    return pc * exp(tc / T * sum(ai * tau ** ei for ai, ei in zip(a, e)))
check("psat at 100 C is one atmosphere", abs(psat_bar(100) - 1.013) < 0.01,
      f"{psat_bar(100):.3f} bar")
check("psat at 180 C matches steam tables", abs(psat_bar(180) - 10.027) < 0.05,
      f"{psat_bar(180):.3f} bar")

# rupture pressure recomputed from the inputs table values, by hand route
dp = 2 * 10e6 * 160e-6 / 3.1e-3 / 1e5
check("rupture differential pressure", abs(dp - S["dp_bar"]) < 1e-9, f"{dp:.2f} bar")
check("gauge and absolute are not conflated",
      abs(S["p_abs_bar"] - S["dp_bar"] - 1.013) < 1e-9)
check("critical temperature inverts saturation pressure",
      abs(psat_bar(S["t_crit"]) - S["p_abs_bar"]) < 0.02, f"{S['t_crit']:.1f} C")

# inventory recomputed a second way, through density of saturated vapour
rho_vap = 1 / 0.194                       # kg/m3 at 180 C
vol = 4 / 3 * pi * (3.1e-3) ** 3
vap_mg = rho_vap * vol * 1e6
check("vapour inventory second route", abs(vap_mg - S["vap_full_mg"]) < 1e-9,
      f"{vap_mg:.3f} mg")
check("even 10 percent moisture holds over 20x the full-volume vapour mass",
      172 * 0.10 / vap_mg > 20, f"{172*0.10/vap_mg:.0f}x")

# leak scaling: rate must grow with diameter squared
check("leak rate scales as diameter squared",
      abs(S["leak_20um"] / S["leak_10um"] - 4) < 1e-9)
check("50 um hole leaks more than the kernel holds in 60 s",
      S["leak_50um"] * 60 > 24)

# measured moisture table integrity and the wet/dry asymmetry headline
rows = list(csv.DictReader(open(os.path.join(ROOT, "data", "moisture_response.csv"))))
check("moisture table has six levels", len(rows) == 6)
unp = {float(r["moisture_pct_wet_basis"]): float(r["unpopped_pct_by_weight"]) for r in rows}
check("wet side asymmetry at two points", abs(unp[16] / unp[12] - S["wet_dry_ratio_2pt"]) < 1e-9)
check("optimum is the minimum unpopped share", unp[14] == min(unp.values()))

# reality-check honesty: the width model must be reported as failing, so
# guard the numbers that force that wording
check("model width really does miss the oven transition",
      S["tc_mc_frac_180"] < 0.6 and S["oven_sd"] < 6,
      f"model {S['tc_mc_frac_180']:.2f} popped by 180 C against 0.96 measured")

# no personal information in public text files
banned = ["".join(x) for x in [("Ma","tt"),("Cal","gary"),("Edmon","ton"),("proton",".me")]]
hits = []
for base, _, files in os.walk(ROOT):
    for f in files:
        if f.endswith((".tex", ".md", ".csv", ".py", ".sh", ".json")):
            text = open(os.path.join(base, f), errors="ignore").read()
            for b in banned:
                if re.search(r'\b'+re.escape(b)+r'\b', text):
                    hits.append(f"{f}:{b}")
check("no personal information strings", not hits, str(hits))

if fails:
    print("FAILED:", fails); sys.exit(1)
print("all checks passed")

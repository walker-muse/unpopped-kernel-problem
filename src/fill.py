#!/usr/bin/env python3
"""Fill @@key@@ placeholders in report.template.tex from
results/placeholders.json. Fails on any leftover placeholder or unused key."""
import json, os, re, sys
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = json.load(open(os.path.join(ROOT, "results", "placeholders.json")))
tpl = open(os.path.join(ROOT, "report.template.tex")).read()
keys = set(re.findall(r"@@([a-z0-9_]+)@@", tpl))
unknown = keys - set(R)
if unknown:
    print("unknown placeholders:", sorted(unknown)); sys.exit(1)
unused = set(R) - keys
if unused:
    print("unused placeholder keys:", sorted(unused)); sys.exit(1)
out = re.sub(r"@@([a-z0-9_]+)@@", lambda m: str(R[m.group(1)]), tpl)
if "@@" in out:
    print("leftover placeholder"); sys.exit(1)
open(os.path.join(ROOT, "report.tex"), "w").write(out)
print(f"filled {len(keys)} placeholders")

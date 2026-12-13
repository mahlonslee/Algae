"""Add tiers from a JSON file to tools/algae/tiers.json, keeping every tier already there.

    python merge_tiers.py TIERS_JSON NEW_TIERS_JSON
"""
import json
import sys

tiers, new = sys.argv[1], sys.argv[2]
with open(tiers, encoding="utf-8") as fh:
    cfg = json.load(fh)
with open(new, encoding="utf-8") as fh:
    add = json.load(fh)
added = [k for k in add if k not in cfg]
for k in added:
    cfg[k] = add[k]
if added:
    with open(tiers, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cfg, fh, indent=1)
        fh.write("\n")
print("added:", " ".join(added) or "none")

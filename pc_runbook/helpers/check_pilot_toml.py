"""List what a pilot.toml names that is not on disk yet. Prints OK when everything is there.

    python check_pilot_toml.py PILOT_TOML
Exit code 0 either way; the caller reads the output.
"""
import os
import sys
import tomllib

with open(sys.argv[1], "rb") as fh:
    c = tomllib.load(fh)
miss = []
q = c.get("qc", {})
for k in ("diamond_db", "taxdump", "organelle_subjects"):
    if not q.get(k) or not os.path.exists(q[k]):
        miss.append(f"[qc] {k} = {q.get(k)!r} does not exist (build_qc_db.ps1, step qc-db)")
markers = c.get("commands", {}).get("markers")
if not markers:
    miss.append("[commands] markers is not set: every bin would be 'unscored' (euk_qc scan-markers)")
else:
    take = False
    for arg in markers:
        if arg == "--lineage":
            take = True
            continue
        if take and arg.startswith("-"):
            take = False
        if take and not os.path.isdir(arg):
            miss.append(f"[commands] markers: lineage folder {arg} does not exist")
for n, p in c.get("host", {}).get("sketches", {}).items():
    if not os.path.exists(p):
        miss.append(f"[host.sketches] {n} = {p} does not exist (step host-sketches)")
if not c.get("host", {}).get("sketches"):
    miss.append("[host.sketches] is empty (step host-sketches writes it)")
refs = c.get("place", {}).get("refs", "")
for m in ("18S", "16S_plastid", "rbcL"):
    if not os.path.exists(os.path.join(refs, m, "meta.json")):
        miss.append(f"[place] refs: {os.path.join(refs, m)} is not built (steps pr2-refs, rbcl-*)")
ani = c.get("ani", {}).get("db", "")
if not ani:
    miss.append("[ani] db is not set (step genome-ani sets it)")
elif not os.path.exists(os.path.join(ani, "index.json")):
    miss.append(f"[ani] db = {ani} has no index yet (step genome-ani)")
print("\n".join(miss) if miss else "OK")

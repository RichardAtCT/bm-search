"""Exploratory (post-freeze): Gaia DR4 PM coherence test (gaia_pm.test) on the unknown held-out groups with
7 <= Z < threshold-or-vetoed, and on the same number of top unknown non-Sgr control-variant groups as a
false-pass reference. One row per group: its highest-Z segment."""
import os, sys, json, numpy as np, pandas as pd
if os.environ.get("GAIA_SERVICE", "esa") == "esa": os.environ["GAIA_ESA"] = "1"
sys.path.insert(0, "/tmp/streams/src")
from multiprocessing import Pool
import gaia_pm
def pick(f, kind, zmin=7.0, n=None):
    d = pd.read_csv(f); d = d[d.known.isna()]
    if "sgr_zone" in d: d = d[(d.sgr_zone != True) | (kind == "on")]
    top = d.sort_values("Z", ascending=False).groupby("group").head(1)
    top = top[top.Z >= zmin] if n is None else top.head(n)
    return top.assign(kind=kind)
def run(r):
    if any(f'"kind": "{r.kind}", "group": {int(r.group)},' in l and 'error' not in l for l in open('/tmp/streams/runs/nearmiss_pm.jsonl')): return None
    try:
        res = gaia_pm.test(r.ra1, r.dec1, r.ra2, r.dec2, r.dm)
    except Exception as e:
        res = dict(error=str(e)[:200])
    out = dict(kind=r.kind, group=int(r.group), variant=r.variant, Z=float(r.Z), dm=float(r.dm), L=float(r.L),
               ra_mid=float(r.ra_mid), dec_mid=float(r.dec_mid), sgr_zone=bool(r.get("sgr_zone", False)), **res)
    with open("/tmp/streams/runs/nearmiss_pm.jsonl", "a") as fh: fh.write(json.dumps(out) + "\n")
    print(out, flush=True); return out
if __name__ == "__main__":
    on = pick("/tmp/streams/runs/heldout_all_on_groups.csv", "on")
    ct = pick("/tmp/streams/runs/heldout_ctrl_groups.csv", "ctrl", n=len(on))
    rows = pd.concat([on, ct]); print(len(on), len(ct), ct.Z.min(), flush=True)
    done = set()
    if os.path.exists("/tmp/streams/runs/nearmiss_pm.jsonl"):
        done = {(json.loads(l)["kind"], json.loads(l)["group"]) for l in open("/tmp/streams/runs/nearmiss_pm.jsonl") if "error" not in l}
    kinds = sys.argv[1].split(',') if len(sys.argv) > 1 else ['on', 'ctrl']
    todo = [r for _, r in rows.iterrows() if (r.kind, int(r.group)) not in done and r.kind in kinds]
    if os.environ.get('REVERSE'): todo = todo[::-1]
    with Pool(int(os.environ.get('NPROC', 2))) as p: p.map(run, todo, chunksize=1)

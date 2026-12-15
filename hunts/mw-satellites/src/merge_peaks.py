"""Merge per-(DM,aperture) peaks into objects: friends-of-friends within LINK deg.
Each object keeps the max-sig entry (its dm, ap) and the number of (dm,ap) maps it appears in."""
import sys, glob, os, numpy as np, pandas as pd
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
OUT = os.environ.get("MWS_OUT", "/tmp/mws/out")
def xyz(ra, dec):
    ra, dec = np.radians(ra), np.radians(dec); return np.c_[np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)]
def merge(P, link_deg=0.05):
    if len(P) == 0: return P
    P = P.reset_index(drop=True)
    X = xyz(P.ra.values, P.dec.values); t = cKDTree(X)
    pairs = t.query_pairs(2*np.sin(np.radians(link_deg)/2), output_type="ndarray")
    from scipy.sparse import coo_matrix
    n = len(P); A = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)) if len(pairs) else coo_matrix((n, n))
    _, lab = connected_components(A, directed=False)
    P = P.assign(obj=lab)
    best = P.loc[P.groupby("obj").sig.idxmax()].copy()
    best["n_maps"] = P.groupby("obj").size().reindex(best.obj).values
    return best.drop(columns="obj").sort_values("sig", ascending=False).reset_index(drop=True)
if __name__ == "__main__":
    fs = sorted(glob.glob(f"{OUT}/peaks/p8_*.csv"))
    P = pd.concat([pd.read_csv(f).assign(p8=int(os.path.basename(f)[3:-4])) for f in fs if os.path.getsize(f) > 5], ignore_index=True)
    M = merge(P); M.to_csv(f"{OUT}/objects.csv", index=False); print(len(fs), "patches", len(P), "peaks", len(M), "objects")

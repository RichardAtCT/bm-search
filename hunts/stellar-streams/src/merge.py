"""Merge overlapping segments (from patches, widths, lengths, distance moduli) into groups.
A segment joins a group if its great-circle pole is within 10 deg of the group's (either sign),
its midpoint lies within 1 deg of the group's great circle and within (L_seg + L_grp)/2 of the group midpoint.
Groups are seeded in order of decreasing Z; each group keeps its best (max-Z) segment."""
import numpy as np, pandas as pd, healpy as hp

def poles(df):
    a = hp.ang2vec(df.ra1.values, df.dec1.values, lonlat=True); b = hp.ang2vec(df.ra2.values, df.dec2.values, lonlat=True)
    p = np.cross(a, b); return p / np.linalg.norm(p, axis=1)[:, None]

def merge(df, pole_tol=10.0, cross_tol=1.0):
    df = df.sort_values("Z", ascending=False).reset_index(drop=True)
    P = poles(df); M = hp.ang2vec(df.ra_mid.values, df.dec_mid.values, lonlat=True)
    gid = -np.ones(len(df), int); seeds = []
    cp = np.cos(np.radians(pole_tol)); sc = np.sin(np.radians(cross_tol))
    for i in range(len(df)):
        if gid[i] >= 0: continue
        gid[i] = len(seeds); seeds.append(i)
        rest = np.nonzero(gid < 0)[0]
        if len(rest) == 0: break
        ok = np.abs(P[rest] @ P[i]) > cp
        ok &= np.abs(M[rest] @ P[i]) < sc
        ang = np.degrees(np.arccos(np.clip(M[rest] @ M[i], -1, 1)))
        ok &= ang < (df.L.values[rest] + df.L.values[i]) / 2
        gid[rest[ok]] = gid[i]
    df["group"] = gid
    g = df.loc[seeds].copy(); g["n_seg"] = df.groupby("group").size().values[np.argsort(np.unique(gid))][:len(seeds)] if False else df.groupby("group").size().reindex(range(len(seeds))).values
    g["dms"] = df.groupby("group")["key"].apply(lambda s: ",".join(sorted(set(k.split("_")[1] for k in s)))).reindex(range(len(seeds))).values
    return df, g.reset_index(drop=True)

"""Split merged objects into: known (near catalogued systems), candidates (sig>=5.5), field nulls (4.5<=sig<5.0)."""
import numpy as np, pandas as pd
O = pd.read_csv("/tmp/mws/out/objects.csv")
K = pd.concat([pd.read_csv("/tmp/mws/known_lvdb.csv"), pd.read_csv("/tmp/mws/known_recent.csv")], ignore_index=True)
K["rad"] = np.maximum(0.2, 2*K.rhalf.fillna(0)/60)
ra, dec = np.radians(O.ra.values)[:, None], np.radians(O.dec.values)[:, None]
kr, kd = np.radians(K.ra.values)[None, :], np.radians(K.dec.values)[None, :]
s = np.degrees(np.arccos(np.clip(np.sin(dec)*np.sin(kd) + np.cos(dec)*np.cos(kd)*np.cos(ra - kr), -1, 1)))
near = s < K.rad.values[None, :]
O["known"] = [";".join(K.key.values[r]) for r in near]
O["is_known"] = near.any(axis=1)
O.to_csv("/tmp/mws/out/objects_flagged.csv", index=False)
O[(~O.is_known) & (O.sig >= 5.5)].to_csv("/tmp/mws/out/cands_imaging.csv", index=False)
F = O[(~O.is_known) & (O.sig >= 4.5) & (O.sig < 5.0)]
F.sample(min(len(F), 1500), random_state=1).to_csv("/tmp/mws/out/field_nulls.csv", index=False)
print(len(O), "objects;", O.is_known.sum(), "known-flagged;", ((~O.is_known) & (O.sig >= 5.5)).sum(), "candidates;", len(F), "field-null pool")

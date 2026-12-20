"""DR4 source id per NEA planet: NEA gaia_dr4_id, else the DR3 id (600 NEA rows lack a DR4 id; DR4 keeps DR3 ids
for the same star in the cases checked via gaiadr4.dr3_neighbourhood). Ids handled as strings (float loses precision)."""
import pandas as pd
def host_ids(nea):
    d4 = nea.gaia_dr4_id.fillna('').astype(str).str.replace('Gaia DR4 ', '').str.strip()
    d3 = nea.gaia_dr3_id.fillna('').astype(str).str.replace('Gaia DR3 ', '').str.strip()
    sid = d4.where(d4.str.isdigit(), d3)
    out = nea.assign(sid=sid, id_from=d4.str.isdigit().map({True: 'dr4', False: 'dr3'}))
    out = out[out.sid.str.isdigit()].copy(); out['sid'] = out.sid.astype('int64')
    return out

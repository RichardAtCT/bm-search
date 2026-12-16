from astroquery.mast import Observations, Catalogs
tic=Catalogs.query_object("TOI-1260",radius=0.002,catalog="TIC")
print(tic['ID','Tmag','Vmag','Teff','rad','mass','ra','dec'][:2])
obs=Observations.query_criteria(target_name=str(tic['ID'][0]),obs_collection=["TESS","HLSP"])
import numpy as np
for r in obs: print(r['obs_collection'],r['provenance_name'],r['sequence_number'],r['t_exptime'],r['t_min'],r['t_max'],r['obs_id'])

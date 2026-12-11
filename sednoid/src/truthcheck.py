import pandas as pd,json,numpy as np,sys
pre,ra,de,mjd0,vE,vN=sys.argv[1],*map(float,sys.argv[2:7])
s=json.load(open(pre+'_stats.json'));c=pd.read_csv(pre+'_cand.csv')
dt=(s['mjd_mid']-mjd0)*24;ra2=ra+(vE*dt/3600)/np.cos(np.radians(de));de2=de+vN*dt/3600
c['sep']=np.hypot((c.ra-ra2)*np.cos(np.radians(de)),c.dec-de2)*3600
print('ccd centre sep deg',round(np.hypot((s['ra']-ra2)*np.cos(np.radians(de)),s['dec']-de2),3))
print(c.sort_values('sep').head(4)[['x','y','sep','snr','snr_h1','snr_h2','vE_as_hr','vN_as_hr','mag','is_fake']].to_string())

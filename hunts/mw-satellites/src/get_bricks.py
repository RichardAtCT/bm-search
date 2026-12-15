import sys; sys.path.insert(0,'/tmp/mws/src'); from dlq import query
for t in ['bricks_s','bricks_n']:
    d=query(f"SELECT brickname, ra, dec, nexp_g, nexp_r, psfdepth_g, psfdepth_r, ebv, npsf FROM ls_dr11.{t} WHERE nexp_g>0 AND nexp_r>0")
    d.to_parquet(f'/tmp/mws/data/raw/ls11_{t}.parquet'); print(t, len(d), flush=True)

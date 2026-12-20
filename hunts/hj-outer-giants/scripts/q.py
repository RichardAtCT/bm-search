"""Cached TAP helpers for this hunt (cache in raw/tap/<name>.parquet + .json with query text and UTC time)."""
import sys, os, json, datetime as dt
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '../../../src'))
import pandas as pd
from common import tap_query, check_row_cap
HERE = os.path.dirname(os.path.abspath(__file__)); RAW = os.path.join(HERE, '../raw/tap'); os.makedirs(RAW, exist_ok=True)
GAIA = 'https://gea.esac.esa.int/tap-server/tap'; NEA = 'https://exoplanetarchive.ipac.caltech.edu/TAP'
def q(name, url, adql, maxrec=2_000_000, async_=False):
    pq, js = f'{RAW}/{name}.parquet', f'{RAW}/{name}.json'
    if os.path.exists(pq):
        if json.load(open(js))['query'] != adql: raise RuntimeError(f'cache {name} made by other query')
        return pd.read_parquet(pq)
    df = tap_query(url, adql, sync_ok=not async_, maxrec=maxrec)
    df.to_parquet(pq, index=False)
    json.dump(dict(query=adql, url=url, timestamp_utc=dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds'), rows=len(df)), open(js, 'w'), indent=1)
    return df

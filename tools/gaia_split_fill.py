"""Fill the Gaia tile cache for a field whose tiles time out on the Gaia archive.

The archive aborts anonymous async jobs after 60 s; dense tiles (e.g. near the LMC) hit that.
For each tile without a cache file, this runs the exact tile query src/crossmatch_gaia.py would
run; if it fails, it runs the same query in N dec sub-strips, concatenates them (duplicates by
source_id removed) and stores the result under the ORIGINAL query text, so the pipeline reads
exactly the rows the full tile query would have returned. No cut or code path changes.

Usage: BM_FIELDS=config/fields_survey.yaml python tools/gaia_split_fill.py s13 [n_strips]
"""
import sys

sys.path.insert(0, "src")
import pandas as pd

import common as C
import crossmatch_gaia as X


def main(name, n=4):
    cfg = C.load_pipeline_config()
    f = C.get_field(name)
    qf = C.query_field(f)
    kind = cfg["archives"].get("gaia_cache_kind", "gaia")
    url = cfg["archives"]["gaia_tap"]
    for i, t in enumerate(C.field_tiles(qf, cfg["query"]["tile_deg"])):
        q = X.build_query(cfg, qf, t)
        stem = f"{f['name']}_{i:03d}"

        def runner(q=q, t=t):
            try:
                return C.tap_query(url, q, sync_ok=False)
            except Exception as e:
                print(f"  tile {i + 1}: full query failed ({str(e)[:60]}); splitting into {n} strips", flush=True)
            d0, d1 = t["dec_min"], t["dec_max"]
            parts = []
            for k in range(n):
                a, b = d0 + (d1 - d0) * k / n, d0 + (d1 - d0) * (k + 1) / n
                sub = q + f" AND dec >= {a:.6f} AND dec < {b:.6f}"
                for attempt in range(3):
                    try:
                        parts.append(C.tap_query(url, sub, sync_ok=False))
                        break
                    except Exception as e:
                        if attempt == 2:
                            raise
            return pd.concat(parts, ignore_index=True).drop_duplicates("source_id")

        df = C.cached_query(kind, q, runner, name=stem)
        print(f"  gaia tile {i + 1}: {len(df)} rows", flush=True)


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 4)

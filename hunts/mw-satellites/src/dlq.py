"""Data Lab TAP sync query with retries on 'too many clients'. Returns pandas DataFrame."""
import io, time, random, requests, pandas as pd
URL = "https://datalab.noirlab.edu/tap/sync"
def query(adql, maxrec=5_000_000, tries=200, timeout=900):
    last = None
    for i in range(tries):
        try:
            r = requests.post(URL, data=dict(QUERY=adql, LANG="ADQL", REQUEST="doQuery",
                                             MAXREC=str(maxrec), FORMAT="csv"), timeout=timeout)
            t = r.text
            if t.lstrip().startswith("<?xml") or "QUERY_STATUS" in t[:500]:
                last = t[:400]
                if "too many clients" in t or "JDBC" in t or "timeout" in t.lower():
                    time.sleep(5 + random.random() * 20); continue
                raise RuntimeError(last)
            return pd.read_csv(io.StringIO(t))
        except (requests.RequestException,) as e:
            last = str(e); time.sleep(10 + random.random() * 20)
    raise RuntimeError("gave up: " + str(last))

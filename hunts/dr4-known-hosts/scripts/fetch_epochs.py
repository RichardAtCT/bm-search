import pandas as pd, requests, zipfile, io, os, sys, time
from concurrent.futures import ThreadPoolExecutor
D='raw/epoch'; os.makedirs(D,exist_ok=True)
ids=[int(x) for x in open(sys.argv[1]).read().split()]
def get(sid):
    fn=f'{D}/{sid}.vot'
    if os.path.exists(fn) and os.path.getsize(fn)>5000: return 'cached'
    for k in range(4):
        try:
            r=requests.post("https://gea.esac.esa.int/data-server/data",timeout=600,data=dict(RETRIEVAL_TYPE="EPOCH_ASTROMETRY",ID=f"Gaia DR4 {sid}",FORMAT="votable",DATA_STRUCTURE="DATAMODEL_GAIA",RELEASE="Gaia DR4",USE_ZIP_ALWAYS="true"))
            if r.ok and r.content[:2]==b'PK':
                z=zipfile.ZipFile(io.BytesIO(r.content)); n=z.namelist()
                if not n: return 'empty'
                open(fn,'wb').write(z.read(n[0])); return 'ok'
            if r.ok: open(fn+'.err','w').write(r.text[:2000]); return 'noPK'
        except Exception as e: err=str(e)
        time.sleep(10)
    return 'fail'
with ThreadPoolExecutor(int(os.environ.get("NT","4"))) as ex:
    for sid,res in zip(ids,ex.map(get,ids)): print(sid,res,flush=True)
open(D+'/_query.txt','a').write(f'{time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime())} DataLink EPOCH_ASTROMETRY DATAMODEL_GAIA for {len(ids)} ids from {sys.argv[1]}\n')

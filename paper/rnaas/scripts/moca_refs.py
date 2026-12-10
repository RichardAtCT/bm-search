import json,re,time,urllib.parse,urllib.request,pandas as pd
d=pd.read_csv('/tmp/rn/novelty_all.csv')
def q(s):
    data=urllib.parse.urlencode({'search-type':'star','search-query':s}).encode()
    for k in range(4):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request('https://mocadb.ca/api/search',data=data),timeout=120).read())
        except Exception as e: time.sleep(5)
out=[]
for _,r in d.iterrows():
    j=q(f'coord({r.ra_deg},{r.dec_deg},10)')
    rec=dict(source_name=r.source_name,moca_name='',moca_sep_arcsec='',moca_spt='',moca_spt_ref='',moca_refs='')
    first=[re.sub('<[^>]+>','',str(x.get('value',''))+' '+str(x.get('label',''))) for x in j[0]['data']]
    if any('No object was found' in f for f in first): out.append(rec); continue
    if any('Multiple objects' in f for f in first):
        m=re.search(r'(\d+)\s+(.*?)\s+\(([\d.]+) arcsec\)',' '.join(first[1:])); rec['moca_name']=m.group(2); rec['moca_sep_arcsec']=m.group(3)
        j=q(f'oid({m.group(1)})')
    secs={s.get('title'):s['data'] for s in j}
    summ={x.get('label','').strip():re.sub('<[^>]+>','',str(x.get('value',''))).strip() for x in secs['SUMMARY TABLE']}
    rec['moca_name']=rec['moca_name'] or summ.get('Designation:','')
    sp=secs.get('ALL SPECTRAL TYPES',[])
    ad=[x for x in sp if 'ADOPTED' in str(x.get('value',''))]
    if ad: rec['moca_spt']=re.sub(r'\s+',' ',ad[0]['label']).strip()+' ('+ad[0]['value'].replace('*ADOPTED*','').strip()+')'; rec['moca_spt_ref']=re.sub('<[^>]+>','',ad[0].get('refs','')).strip()
    rec['moca_refs']='; '.join(sorted({re.sub('<[^>]+>','',x.get('label','')).strip()+' ['+re.sub('<[^>]+>','',x.get('value','')).replace('Scope: ','').strip()+']' for x in secs.get('RELEVANT REFERENCES',[])}))
    out.append(rec); print(rec,flush=True)
pd.DataFrame(out).to_csv('/tmp/rn/moca_refs.csv',index=False)

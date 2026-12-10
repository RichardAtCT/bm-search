import warnings; warnings.filterwarnings('ignore')
from astroquery.vizier import Vizier
v=Vizier(); v.VIZIER_SERVER='vizier.cfa.harvard.edu'; v.TIMEOUT=180
cats={}
for kw in ['brown dwarf','ultracool','L dwarf','T dwarf','late-M dwarf','brown dwarfs candidates','substellar']:
    try:
        r=v.find_catalogs(kw, max_catalogs=1000)
        for k,c in r.items(): cats[k]=c.description
        print(kw,len(r),flush=True)
    except Exception as e: print(kw,'ERR',e,flush=True)
import json; json.dump(cats,open('vz_cats.json','w'),indent=0); print(len(cats))

from astroquery.mast import Observations
obs=Observations.query_criteria(target_name="355867695",obs_collection="TESS",t_exptime=120)
prods=Observations.get_product_list(obs)
lc=Observations.filter_products(prods,productSubGroupDescription="LC")
lc=lc[[('-s_lc' in f) and ('s0014-s0' not in f) for f in lc['productFilename']]]
print(len(lc)); Observations.download_products(lc,download_dir='lc',cache=True)

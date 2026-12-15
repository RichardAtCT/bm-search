"""Assemble the machine-readable catalogue of every object this hunt reports on (three groups)."""
import pandas as pd, numpy as np, json
rows=[]
v=pd.read_csv('verify_esa_transit.csv',dtype={'sid':str})
ctrl={'TOI-1260':0.025,'K2-284':0.037,'TIC 390586021':0.0,'TOI-1533':0.025,'TOI-3693':0.013,'TOI-5614':0.0,'TOI-1416':0.037,'WASP-68':0.05,'TOI-756':0.05,'TOI-5217':0.037}
dai={'TOI-1260','TIC 390586021','TOI-5614'}
note1={'TOI-1260':'archival HARPS-N RVs (Georgieva+2021) show +26 to +36 m/s/yr trend; DR4 orbit predicts |slope| ~32 (5-147)',
 'TOI-1533':'TRES drift ~200 m/s over 2 yr (Mantovan+2026) consistent with predicted K~148 m/s',
 'TOI-1416':'not recovered (dlnL 7.7); ESA GEC paper already calls the 12.5 d orbit spurious',
 'TOI-3693':'weak; blind periodogram prefers 163 d','WASP-68':'wide stellar companion may confuse astrometry',
 'TOI-756':'this is TOI-756 d (ESA GEC); planet c capped <5.2 MJ (95%) with d included'}
for _,r in v.iterrows():
    rows.append(dict(object=r.host,gaia_dr4_source_id=r.sid,group='A: ESA candidate outer companion of transit host, independent refit',
      P_d=round(r.esa_P,1),e=round(r.esa_e,2),a0_mas=round(r.our_a0,3),inc_deg=round(r.our_i,1),m2_MJ_50=round(r.m2_MJ,1) if pd.notna(r.m2_MJ) else None,
      stat_dlnL=round(r.our_dlnL,1),frac_controls_ge=ctrl.get(r.host),
      prior_work='gaia_exoplanet_candidates (ESA)'+('; Dai+2026 arXiv:2612.10883' if r.host in dai else ''),note=note1.get(r.host,'')))
u=pd.read_csv('uncovered_constrained.csv',dtype={'sid':str})
nssn={'TYC 4998-437-1 b':'NSS orbit + nss_masses 37.6 MJ (validation)','HIP 105707 b':'NSS orbit + nss_masses 26.7 MJ (validation)',
 'HD 178911 B b':'NSS orbit + nss_masses 7.9 MJ (validation)','HD 16760 b':'NSS orbit, face-on stellar companion (known)',
 'TOI-756 c':'NSS orbit belongs to TOI-756 d; c capped <5.2 MJ with d included','HD 5388 b':'true mass already known (pre-DR4); NSS orbit at 57.9 d',
 'eps Ind A b':'long-period; signal not period-specific (trend)','BD+37 3172 b':'not period-specific (same-star null), rejected',
 'HIP 10090 b':'not period-specific, trend','Kepler-93 c':'period unknown, constrained fit inconsistent',
 'HD 35759 b':'period-specific: 0/37 same-star scrambles and 0/25 G-matched controls reach it; NEW hint',
 'TIC 52059926 b':'transiting: best inclination 88 deg matches transit (validation); 8% of controls reach it',
 'TOI-4465 b':'marginal (4% of controls)'}
for _,r in u.iterrows():
    det=r.planet in ('HD 35759 b','TIC 52059926 b','HD 178911 B b','TYC 4998-437-1 b','HIP 105707 b')
    rows.append(dict(object=r.planet,gaia_dr4_source_id=r.sid,group='B: RV planet not in ESA known-system tables, RV-constrained fit',
      P_d=round(r.P,2),e=round(r.e,3),msini_MJ=round(r.msini,2),inc_deg=round(r.best_inc,1),
      m2_MJ_16=round(r.m16,2),m2_MJ_50=round(r.m50,2),m2_MJ_84=round(r.m84,2),m2_MJ_95cap=round(r.m95,2),stat_dlnL=round(r.dchi2/2,1),
      result='true-mass measurement' if det else '95% upper limit',prior_work='',note=nssn.get(r.planet,'')))
b=pd.read_csv('blind_table.csv',dtype={'sid':str}); h=pd.read_csv('hosts.csv',dtype={'sid':str}).set_index('sid')
expl={'Ross 458':'known M0.5+M7 binary (AB)','Kapteyn':'perspective acceleration: expected 1.100, fitted 1.100 mas/yr^2',
 "Barnard's star":'perspective acceleration: expected 1.28, fitted 1.34 mas/yr^2',"Teegarden's Star":'perspective acceleration: expected 0.185, fitted 0.186 mas/yr^2',
 'HD 87646':'known close stellar companion (22 au) + 57 MJ brown dwarf c (Ma+2016); RUWE missing in DR4',
 'GJ 900 A':'known hierarchical triple; RUWE missing in DR4','WASP-131':'SPHERE companion at 0.19" (arXiv:2001.08224); ipd_gof_harmonic 0.85',
 'WASP-2':'known M-dwarf companion at 0.7"','WASP-85 A':'visual binary A-B 1.5"; ipd_gof_harmonic 3.5','TOI-5143':'ipd_frac_multi_peak 70, ipd_gof_harmonic 2.7: blend',
 'TOI-1130':'outer companion already in Dai+2026 (arXiv:2612.10883, DR4 joint fit); our blind orbit P~955 d, a0 0.13 mas predicts |dRV/dt| 109 (30-243) m/s/yr vs Korth+2023 181+-8',
 '2MASS J21252752-8138278':'RUWE 5.75; imaging-planet host','HIP 39017':'host of imaged companion; weak',
 'HD 213885':'M-dwarf pair at 23.6 and 55 au (exoplanet.eu)','TOI-2589':'ipd_frac_multi_peak 23, gof_harm 0.75',
 'TOI-1443':'P near 91 d (quarter-year, scan-law alias risk)','TOI-1855':'P near half-year alias','TOI-5532':'long-period curvature (P at grid edge); no literature trend found',
 'TOI-3585':'weak','TOI-564':'weak','WASP-130':'weak'}
for _,r in b[(b.role=='host')&(b.stat>10)].sort_values('stat',ascending=False).iterrows():
    name=h.host.get(r.sid,'?')
    rows.append(dict(object=name,gaia_dr4_source_id=r.sid,group='C: blind search, host above post-hoc stat>10 (not significant vs controls)',
      P_d=round(r.P,1),e=r.e,a0_mas=round(r.a0,3),inc_deg=round(r.inc,1),stat_dlnL=round(r.stat,1),
      result='passes pre-registered threshold' if r.stat>197.6 else 'post-hoc lead only',note=expl.get(name,'')))
c=pd.DataFrame(rows); c.to_csv('../out/catalog.csv',index=False); print(len(c)); print(c.group.value_counts())

"""Step 8: post-freeze vetting flags on candidates (do not change the frozen cuts or the score).
A candidate with no flag is a 'strong candidate companion'. Flags:
  simbad_background  SIMBAD object within 3" is a galaxy, QSO, giant, variable or other distant type
  crowded_host       host has >= 3 passing pairs (cluster, moving group or bad host)
  possible_host_blend channel A and separation < 7" (CatWISE splits/blends of the host; 56 such vs 2 known)
  low_purity_bin     control purity for the separation bin < 0.75
  host_suspect       host M_G > 15, or host RUWE > 1.4 with G > 18 (spurious nearby parallaxes, e.g. bulge/LMC)
  duplicate_row      another candidate row within 3" (CatWISE split of one object); the first row is kept
Novelty (column 'novelty'): 'SIMBAD ultracool' if SIMBAD calls it BD*/BD? or gives an L/T/Y type,
'SIMBAD companion name' if its SIMBAD name ends in a component letter B-E, else 'not in SIMBAD as UCD'.
  shared_source      the same CatWISE/Gaia source is paired with hosts whose parallaxes differ by > 20%
                     (hosts that agree are taken as one multiple system)
  crowded_field      |b| < 10 deg or inside the Magellanic Clouds (channel B has no latitude cut)
  bright_odd         W2 < 10 (bright enough to be a known star or artefact; check by hand)
Writes data/derived/companions/candidates_vetted.csv."""
import numpy as np, pandas as pd
from astropy.coordinates import SkyCoord
from comp_common import REPO, load_hosts

BG = {'G', 'QSO', 'RR*', 'HB*', 'RG*', 'AGN', 'rG', 'RB?', 'Rad', 'EB*', 'C*', 's*b', 'AB*', 'Ce*', 'LP*', 'Mi*', 'gLe',
      'GiC', 'BLL', 'Sy1', 'Sy2', 'SN*', 'X', 'IR', 'Em*', 'V*', 'Or*', 'GrG', 'ClG', 'PN', 'WD*', 'WD?'}


def main():
    d = REPO / "data/derived/companions"
    c = pd.read_csv(d / "candidates_simbad.csv", dtype={"cc_flags": str})
    h = load_hosts().set_index("source_id")
    c["host_ruwe"] = h.ruwe.reindex(c.host_source_id.values).values
    c["host_M_G"] = c.host_g - 5 * np.log10(100 / c.host_plx_mas)
    c["dist_pc"] = 1000 / c.host_plx_mas
    key = c.source_name.fillna(c.gaia_source_id.astype("Int64").astype(str))
    sky = SkyCoord(c.ra.values, c.dec.values, unit="deg")
    lmc = sky.separation(SkyCoord(80.89, -69.76, unit="deg")).deg < 8
    smc = sky.separation(SkyCoord(13.19, -72.83, unit="deg")).deg < 4
    f = pd.DataFrame({
        "simbad_background": c.simbad_otype.isin(BG),
        "crowded_host": c.n_on_host >= 3,
        "possible_host_blend": (c.list != "B") & (c.sep_arcsec < 7),
        "low_purity_bin": c.purity_sep < 0.75,
        "host_suspect": (c.host_M_G > 15) | ((c.host_ruwe > 1.4) & (c.host_g > 18)),
        "shared_source": (key.map(key.value_counts()) > 1) & (key.map(c.groupby(key).host_plx_mas.max() / c.groupby(key).host_plx_mas.min()) > 1.2),
        "crowded_field": (c.host_abs_b_deg < 10) | lmc | smc,
        "bright_odd": c.w2mpro < 10,
    })
    i, d2, _ = sky.match_to_catalog_sky(sky, nthneighbor=2)
    f["duplicate_row"] = (d2.arcsec < 3) & (np.arange(len(c)) > i)
    sid = c.simbad_id.fillna("").str.strip(); st = c.simbad_sptype.fillna("").astype(str)
    c["novelty"] = np.where(c.simbad_otype.isin(["BD*", "BD?"]) | st.str.match(r"^[LTY]"), "SIMBAD ultracool",
                   np.where(sid.str.contains(r"\s[B-E]$|[0-9][B-E]$", regex=True), "SIMBAD companion name", "not in SIMBAD as UCD"))
    c["vet_flags"] = f.apply(lambda r: ";".join(k for k, v in r.items() if v), axis=1)
    c["vet_flags_any_status"] = c.vet_flags  # same flags on known companions: how much vetting costs
    c.loc[c.status != "candidate companion", "vet_flags"] = ""
    c["strong"] = (c.status == "candidate companion") & (c.vet_flags == "")
    c.to_csv(d / "candidates_vetted.csv", index=False)
    cc = c[c.status == "candidate companion"]
    print("candidates", len(cc), "strong", int(c.strong.sum()))
    print(f[c.status == "candidate companion"].sum())
    s = c[c.strong]
    print(s.groupby(["list", "sep_bin"]).size()); print(s.novelty.value_counts())
    k = c[c.status == "known companion"]
    print("known companions passing the same vetting:", int((k.vet_flags_any_status == "").sum()), "of", len(k))
    print(k.vet_flags_any_status.str.split(";").explode().value_counts())


if __name__ == "__main__":
    main()

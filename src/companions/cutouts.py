"""Image check panels for strong candidates: Legacy Surveys DR10 (DR9 fallback) optical grz and unWISE neo7
W1/W2, both from the legacysurvey.org viewer cutout service, centred on the candidate (J2016-ish images),
with the candidate (green circle, moved to 2016.0) and host (red cross) marked.
PNG panels -> data/derived/companions/cutouts/NNN_<name>.png; raw JPEGs cached in data/raw/companions/cutouts/."""
import io, time, urllib.request
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
from comp_common import REPO, move_deg, GAIA_DR4_JYEAR

RAW = REPO / "data/raw/companions/cutouts"; OUT = REPO / "data/derived/companions/cutouts"
RAW.mkdir(parents=True, exist_ok=True); OUT.mkdir(parents=True, exist_ok=True)
URL = "https://www.legacysurvey.org/viewer/cutout.jpg?ra={ra:.6f}&dec={dec:.6f}&layer={layer}&pixscale={ps}&size={n}"


def get(ra, dec, layer, ps, n, tag):
    f = RAW / f"{tag}_{layer}.jpg"
    if not f.exists():
        for k in range(3):
            try:
                b = urllib.request.urlopen(URL.format(ra=ra, dec=dec, layer=layer, ps=ps, n=n), timeout=90).read()
                f.write_bytes(b); break
            except Exception:
                time.sleep(5 * (k + 1))
    return np.asarray(Image.open(f)) if f.exists() else None


def panel(i, r):
    tag = f"{i:03d}"
    ra, dec = move_deg(r.ra2017, r.dec2017, r.pmra_mas_yr, r.pmdec_mas_yr, GAIA_DR4_JYEAR, 2016.0)
    hra, hdec = r.host_ra2016, r.host_dec2016
    fov = max(60.0, 2.6 * r.sep_arcsec)
    opt = get(ra, dec, "ls-dr10", 0.262 * max(1, fov / 60), 230, tag)
    if opt is None or opt.std() < 2:
        opt = get(ra, dec, "ls-dr9", 0.262 * max(1, fov / 60), 230, tag + "n")
    wise = get(ra, dec, "unwise-neo7", 2.75 * max(1, fov / 60) / 2.75 * 1.0, int(min(240, fov / 1.0)), tag)
    fig, axs = plt.subplots(1, 2, figsize=(7, 3.6))
    for ax, im, title in zip(axs, [opt, wise], ["Legacy Surveys grz", "unWISE W1/W2"]):
        ax.set_xticks([]); ax.set_yticks([]); ax.set_title(title, fontsize=9)
        if im is None:
            ax.text(0.5, 0.5, "no image", ha="center", transform=ax.transAxes); continue
        ny, nx = im.shape[:2]; ax.imshow(im, origin="upper")
        scale = nx / fov  # pixels per arcsec
        ax.add_patch(plt.Circle((nx / 2, ny / 2), 3 * scale, fill=False, color="lime", lw=1.2))
        dx = (hra - ra) * np.cos(np.radians(dec)) * 3600; dy = (hdec - dec) * 3600
        ax.plot(nx / 2 - dx * scale, ny / 2 - dy * scale, "x", color="red", ms=8, mew=1.5)
    nm = r["name"]
    fig.suptitle(f"{nm}  |  {r.dist_pc:.0f} pc, sep {r.sep_arcsec:.1f}\"  |  {r.est_type}", fontsize=9)
    fig.tight_layout(); out = OUT / f"{tag}_{nm.replace(' ', '_')}.png"; fig.savefig(out, dpi=110); plt.close(fig)
    return str(out)


def main():
    s = pd.read_csv(REPO / "data/derived/companions/candidates_novelty.csv", dtype={"cc_flags": str})
    from comp_common import load_hosts
    h = load_hosts().set_index("source_id")
    hr = h.reindex(s.host_source_id.values)
    s["host_ra2016"], s["host_dec2016"] = move_deg(hr.ra.values, hr.dec.values, hr.pmra.values, hr.pmdec.values, GAIA_DR4_JYEAR, 2016.0)
    s["name"] = np.where(s.source_name.notna(), "CWISE " + s.source_name.fillna(""), "Gaia DR4 " + s.gaia_source_id.astype("Int64").astype(str))
    s["est_type"] = np.where(s.w1w2 >= 0.9, "red", np.where(s.list == "B", np.where(s.M_G >= 17.5, "L", "M8-L0"), np.where(s.M_W2 >= 10.3, "L", "M8-L0")))
    rows = list(s.iterrows())
    with ThreadPoolExecutor(4) as ex:
        paths = list(ex.map(lambda ir: panel(*ir), rows))
    s["cutout"] = paths
    s.to_csv(REPO / "data/derived/companions/candidates_novelty.csv", index=False)
    print(len(paths), "panels")


if __name__ == "__main__":
    main()

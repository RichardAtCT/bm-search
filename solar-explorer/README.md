# Everything Orrery

A browser view of every known small body in the Solar System: all ~1.6 million
minor planets in the MPC's MPCORB file plus its ~1,000 comets, moved along their
orbits on the GPU (WebGL 2), with filters, search, an "Is it known?" sky-position
check, and a shared list of community candidates.

## Build the data

```
mkdir -p /tmp/sse/raw && cd /tmp/sse/raw
curl -o MPCORB.DAT.gz https://minorplanetcenter.net/iau/MPCORB/MPCORB.DAT.gz && date -u > MPCORB.fetched
curl -o CometEls.txt https://minorplanetcenter.net/iau/MPCORB/CometEls.txt
python3 build/build_data.py /tmp/sse/raw /tmp/sse/site/data
ln -sfn /tmp/sse/site/data site/data
cd site && python3 -m http.server 8765
```

The data files (~60 MB) stay out of git. Format notes are in `build/build_data.py`.

## Accuracy

Positions are two-body orbits from the MPCORB epoch (2026 June 9 for 99.9% of objects).

- `test/accuracy.js`: against JPL Horizons, nine test objects (NEOs to Sedna) are within 0.54′
  six months either side of the epoch; two years out errors reach ~10′, ten years out up to ~1°
  for main-belt objects (planetary perturbations are ignored).
- `test/skybot_cone_check.js`: a 15′ cone at RA 80°, Dec +23° on 2026-12-12 returns all 17
  objects SkyBoT lists there, with offsets matching SkyBoT to ~0.5′.
- `test/candidate_match_check.js`: a two-detection track built from SkyBoT's position of
  (20671) 1999 UX48 is matched to that object.

## Candidates

The Candidates tab stores submissions in the artifact's shared database (`cands/{user}`
documents). A candidate is a lead, not a discovery: real discoveries are reported to the
Minor Planet Center, and the page drafts MPC 80-column lines for that.

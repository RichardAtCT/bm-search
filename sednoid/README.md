# Distant-TNO digital-tracking search (archival DECam)

Exploratory code for a shift-and-stack ("digital tracking") search of long single-night DECam
sequences from the NOIRLab Astro Data Archive, aimed at very distant, slow Solar System bodies
(sednoid-like distances, 50-1000 au). Not related to the brown-dwarf pipeline in the repo root.

- `src/track.py`: per CCD-night alignment, fake injection, difference imaging, masking, shift-and-stack over a rate lattice.
- `src/run_field.py`: select exposures for a field and nights, download per-CCD HDUs, run the tracker in parallel.
- `src/link.py`: filter candidates and link them across nights.
- `src/truth.py`, `src/truthcheck.py`: blind recovery of known TNOs (SkyBoT + JPL Horizons).
- `src/forced.py`, `src/fit3d.py`: targeted re-search of a lead and a bound straight-line distance fit.
- `src/summary.py`: area, stack depth and fake-recovery completeness per field.

Anything this code finds that is not a known object is a lead to check, not a discovery.
Scripts locate the working root from their own path (`ROOT`); data and outputs go under `data/` and `out/` there.

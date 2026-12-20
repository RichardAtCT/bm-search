# Audit and replication: hot-Jupiter outer-giant companions in Gaia DR4

Skydex hunt `hot-jupiter-outer-giant-companions`. Independent replication of the 726-host "3x acceleration excess" entry
(`gaia-dr4-hot-jupiter-outer-giant-companions`) with field controls on the same patch of sky and our own epoch-astrometry fit.

- `prereg/audit.md`: pre-registration (draft until Richard approves the freeze).
- `scripts/`: 01 NEA pull, 02 DR4 gaia_source + NSS membership, 03 host classes, 04 exploratory replication of the entry's
  matching, 05 field-star pools (one 2-deg cone per host). `ids.py`: DR4 id with DR3 fallback (ids kept as strings).
- `src/epochfit.py`: fitter copied unchanged from `hunts/dr4-known-hosts` (branch claude/project-thread-of5v4n).
- `raw/` (not in git): cached archive queries with query text and UTC time.

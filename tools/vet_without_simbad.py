"""Run src/vet.py unchanged except that SIMBAD is skipped (labels only).

Used on 2026-12-09 when both SIMBAD TAP services were down (CDS 404, CfA mirror 504),
which made each lookup take minutes. Every note then reads 'SIMBAD query failed: ...'.
Rerun `make vet report FIELD=...` when SIMBAD is back to fill those in.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import vet  # noqa: E402


def _no_simbad(row, cfg):
    raise RuntimeError("SIMBAD unavailable on 2026-12-09 (CDS 404, CfA mirror 504); not checked")


vet.simbad_lookup = _no_simbad
if __name__ == "__main__":
    vet.main()

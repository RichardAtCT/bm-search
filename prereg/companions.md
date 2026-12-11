# Pre-registration: wide ultracool companion search (version C1)

STATUS: FROZEN

Frozen 2026-12-11 ~11:00 UTC on Richard's approval (decision card: "Freeze and score held-out").
After this point, any change that affects held-out scoring goes in CHANGELOG.md with the reason.

Scope doc: https://claude.ai/artifact/RuEN31TVBavjQCj2caTZPb. Code: `src/companions/`.
Cuts are the `CUTS` dict in `src/companions/select_pairs.py`; the file hashes below are
filled in at the freeze, and `score.py --split heldout` refuses to run unless this file
says FROZEN and every hash still matches.

## Data (already pulled, cached in data/raw/companions/ with query text)

- Hosts: Gaia DR4, parallax > 10 mas and parallax S/N > 10, all 768 HEALPix level-3 pixels: 1,567,387 stars.
- Co-mover pool: Gaia DR4, total motion >= 30 mas/yr and parallax > 3 mas: 5,538,150 sources.
- Channel A raw: IRSA upload join of every host with motion >= 100 mas/yr against catwise_2020
  within 10,000 au (cap 1,200"), motion within 50 mas/yr + 20% of host motion per axis.
- Control: the same join with every host moved +1 deg in Dec (-1 deg above Dec +80).

## Cuts (tuned on the tuning half and the control only)

Channel A (CatWISE), primary list:
host |b| >= 10 deg; 3" < separation <= 300"; W2 <= 16.5; motion S/N >= 8; motion difference
from host < 3 sigma, sigma = CatWISE error (+) 20 mas/yr (+) 10% of host motion per axis;
M_W2 >= 9.5 and W1-W2 >= 0.15 (host distance); M_W2 <= 11.8 + 1.5 (W1-W2);
no Gaia counterpart within 2" with M_G < 15.5 at the host's distance.
Extended list: same, but W1-W2 >= 0.6 and 5 <= motion S/N < 8 (lower purity, reported apart).

Channel B (Gaia DR4 pairs): host motion >= 50 mas/yr; 2" <= separation <= 300" and <= 10,000 au;
motion within 10 mas/yr + 10% of host motion per axis; parallax S/N >= 10 and within 3 sigma
of the host's; RUWE < 1.4; BP-RP >= 2.5 or missing; M_G >= 15.5 at the host's distance.

Changes from the scope doc, each chosen from the tuning half and the control:
motion S/N 5 -> 8 (control showed chance pairs dominate below 8); separation capped at 300"
(chance pairs grow with area); |b| >= 10 for channel A (in the plane the control rate equals
the pair rate; 86% of raw passes were there); colour-magnitude consistency cut; W1-W2 0.2 -> 0.15;
channel B quality cuts (RUWE, parallax S/N, colour) that remove spurious faint Gaia solutions.

## Truth list and split

UltracoolSheet v2.1.0 rows with a higher-mass companion, plus Rothermich et al. 2024 Table 1
CWISE companions not already in UltracoolSheet. Each tied to the host-sample star nearest the
listed separation with a loosely consistent motion: 259 of 373 tied.
Split by the host's HEALPix level-12 index parity (source_id // 2^35): 128 tuning, 131 held out.
(The scope said source_id parity, but 97% of DR4 source_ids are even, so it cannot split.)

In scope for the yardstick: separation 5"-300" and <= 10,000 au, spectral type M8 or later
(or untyped), host motion >= 100 mas/yr. Tuning half: 66 in scope.
A companion counts as found when a passing row of the right host lies within 5" of its
position moved to the catalogue epoch.

## Tuning-half result (seen; optimistic)

42 of 66 found (64%): channel A 33, channel B 19 (some found by both); extended list adds 3.
Whole sky: 1,509 channel A pairs (+511 extended), 403 channel B pairs.
Chance pairs (whole-sky control, `src/companions/chance_rates.py`): channel A 767 control vs
1,509 pairs; purity 86% at 3-30", 52% at 30-60", 51% at 60-120", 30% at 120-300".
Channel B 73 control vs 403 pairs; purity 100% below 30", 52% at 120-300".

## What is reported for the held-out half (scored once, after the freeze)

Found / in scope overall and per channel with 68% intervals; by separation (5-30, 30-60,
60-120, 120-300"), by W2 and by spectral class (M8-M9, L, T/Y); every miss with the cut that
lost it (`misses.csv`). No pass/fail number. Candidate list: every passing pair whose companion
is not in the truth list, with the control's chance rate for its separation and latitude bin.
Unlisted objects are candidate companions only.

## File hashes

src/companions/chance_rates.py sha256: 7b41606d2deab91493558cc54d018e1200ef27559451f3d74a12b86b434780c8
src/companions/comp_common.py sha256: c3d17a59ecea9b214b910885cc79850d975b25c9f42f917bb91f6c90030c13cf
src/companions/gaia_pull.py sha256: 192a5f93fd90c24010f0c87abcba3dc20d28d525790289f4cb8d64fe839221b1
src/companions/irsa_join.py sha256: dfd1a720f543215a1a05ff25b9f9cdddd867bfd68062558890d6989910ccbd8e
src/companions/score.py sha256: 97289f4938daaa9f944d13ce615037510a37469d464f414b3714d7ec6e0ff271
src/companions/select_pairs.py sha256: 9b18fc28ad41eef97eab316ddba7446820ae5de6c9947b41c54e9489838c8623
src/companions/truth_pairs.py sha256: 4e388f16fcd74637531bb90dde1dde7c60976221fb1db73c00e8f2ea7da769c3

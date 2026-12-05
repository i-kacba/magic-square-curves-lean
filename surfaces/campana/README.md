# Campana fibrations and abc on the nine-square surface

Is there a fibration onto a curve whose Campana orbifold base (inf-multiplicities) is of general type? Such a fibration
is the mechanism by which abc acts on rational points of a simply connected surface, through Orbifold Mordell. The
question is asked of:
- the nine-square surface (its minimal resolution W);
- the pair (W, E) with the 256 exceptional curves deleted;
- the plane orbifold (P², the nine cell lines with weight 2);
- the smooth 128-fold quasi-étale cover X.

**Status:** one written report ([REPORT.md](REPORT.md)) and one independent referee report
([REFEREE.md](REFEREE.md)) by an AI agent of another model family; computations modulo primes with a lifting argument;
not peer reviewed; nothing here decides the existence question.

**Result:**
- *Excluded* on W, on (W, E) and on the plane orbifold.
- *On X:* only the signature (2,3,k≥7) is left, and its exclusion is partial (REPORT.md §7, with the list of runs not
  done).
- *Scope:* such a fibration would give finiteness on the base only. Excluding it does not show that abc cannot imply
  finiteness by some other argument.

Background: the symmetric-differential engine and its regularity criterion are in
[../differentials/REPORT.md](../differentials/REPORT.md) and [../../nine/genus-one/REPORT.md](../../nine/genus-one/REPORT.md)
(refereed in [../../reviews/differentials/REPORT.md](../../reviews/differentials/REPORT.md)). The rational curves
(Carlson) are verified in [../../carlson/REPORT.md](../../carlson/REPORT.md).

## Files

| file | what it does |
|---|---|
| `lib/symdiff.py`, `lib/modlin.py` | the engine: sections of S^mΩ(nh) character by character, dense linear algebra mod p; identical copies of `../../nine/genus-one/scripts/` |
| `lib/binforms.py` | binary forms of plane tensors at a point, Hankel minors |
| `lib/series.py` | truncated power series transverse to a line (multiplicities along shared coincidence lines) |
| `lib/cover_eval.py` | points of V over F_p and evaluation of (twisted) tensors there |
| `rankone.py` | rank-one test for reflexive forms, steps 1–2 (degree 4 and 6) |
| `rankone_support.py` | step 3: touched pairs, maximal cliques, Singular inputs `out/clique_m6_p524287_*.sing` |
| `twist.py` | twisted spaces T_S^m on the cover (`python3 twist.py M J S ...` or `... all-orbits`) |
| `rr_check.py` | control of `twist.py` against orbifold Riemann–Roch |
| `cover_tau.py` | degree 4 on the cover: genericity of τ, T_S^4 = τ·H⁰(O(h)⊗L_S) |
| `rankone_pair.py` | degree 6 on the cover, stabiliser of index 2: linear stage |
| `rankone_pair_support.py` | degree 6, index 2: support stage, Singular inputs |
| `validate.py`, `validate_quadrics.py` | controls with a known pure square |
| `data/` | result tables of the full runs and the Singular certificates (below) |
| `referee/` | the referee's independent code (Sage) and its results |

`data/`:
- `rankone_m4_p524287.json`, `rankone_m4_p524269.json`, `rankone_m6_p524287.json`: steps 1–2;
- `support_m6_p524287.json`: deficient blocks, touched pairs, cliques;
- `cliques_m6.sing`, `singular_m6.txt`: the 58 clique systems and their verdicts;
- `twist_m{3,4,6}_j0_p524287.json`, `twisted_dimensions.md`: all 33 orbits of twisted spaces;
- `rr_check.json`: the Riemann–Roch control;
- `cover_tau.txt`: the degree-4 check on the cover;
- `pair_m6.json`, `pair_support.md`, `certificates/`: degree 6 on the cover, index 2;
- `validate.txt`, `validate_quadrics.txt`: control outputs.

## Rerunning

Requirements:
- Python 3 with numpy (`python3`, or `sage -python`) for all scripts in this folder;
- Singular 4 for the `.sing` files;
- Sage only for `referee/verify.py`.

Every script uses one core, writes to `out/` and caches the ambient kernels there. Timings are wall-clock on one
shared core; this folder was run as shipped with the commands below.

| command | checks | time | result to compare |
|---|---|---|---|
| `python3 validate.py` | controls: a known pure square is detected and refused; ω₄, ω₃ not pure powers | < 1 min | `data/validate.txt` |
| `python3 validate_quadrics.py` | the quadrics written for Singular vanish at the known pure square | < 1 min | `data/validate_quadrics.txt` |
| `python3 rankone.py 4` and `python3 rankone.py 4 524269` | reflexive quartics: no 4th power | 6 s each | `data/rankone_m4_p*.json` |
| `python3 rankone.py 6` | reflexive sextics, steps 1–2 (36 deficient blocks expected) | 4 min | `data/rankone_m6_p524287.json` |
| `python3 rankone_support.py 6` | cliques; writes `out/clique_m6_p524287_*.sing` | 3 min | `data/support_m6_p524287.json` |
| `Singular -q data/cliques_m6.sing` (or each `out/clique_m6_*.sing`) | 58 lines ending in `dim 0` | 1 s | `data/singular_m6.txt` |
| `python3 rr_check.py` | twisted spaces against orbifold Riemann–Roch (9 cases) | 3 min | `data/rr_check.json` |
| `python3 cover_tau.py` | τ generic; T_S^4 = τ·H⁰(O(h)⊗L_S) for the 8 two-line types | 1 min | `data/cover_tau.txt` |
| `python3 twist.py 3 0 all-orbits` | all 33 orbits, degree 3 | 4 min | `data/twist_m3_j0_p524287.json` |
| `python3 twist.py 4 0 all-orbits` | all 33 orbits, degree 4 | 13 min | `data/twist_m4_j0_p524287.json` |
| `python3 twist.py 6 0 0,1 0,2 0,3 0,4 0,6 1,4 1,6 6,7` | degree 6, the 8 two-line orbits (reduced run) | 1 min (plus about 8 min the first time, for the ambient space) | rows of `data/twist_m6_j0_p524287.json` |
| `python3 twist.py 6 0 all-orbits` | degree 6, all orbits (not rerun here: the 16 four-line orbits take 1–7 min each, the six- and eight-line orbits 20–60 min each on one core) | several hours | `data/twist_m6_j0_p524287.json` |
| `python3 rankone_pair.py 6 0,1` | degree 6 on the cover, index 2, linear stage for S = {0,1} (reduced: one of the eight two-line types) | 11 min, of which about 10 for the ambient space and T_S | row of `data/pair_m6.json` |
| `python3 rankone_pair_support.py 6 0,1` | support stage; writes `out/pairsupp_m6_S0-1_{both,block1}.sing` | 15 min | `data/pair_support.md` |
| `Singular -q data/certificates/<file>.sing` | the shipped index-2 certificates: `dim 0` | under 1 min each, except the {1,6} joint system: 19 min | `data/pair_support.md` |
| `cd referee; sage -python verify.py 4; sage -python verify.py 4 -1; sage -python verify.py 3` | referee's independent check at p = 65521, degrees 4 and 3, τ | 15 s | `referee/verify_m4_m3.txt` |
| `cd referee; sage -python verify.py 6; Singular -q cliques6.sing` | referee's degree-6 check; writes `cliques6.sing` (as shipped) | 1.5 min | `referee/verify_m6.txt` |
| `cd referee; sage -python rr_control.py` | referee's Riemann–Roch control for {1,4} | 2 s | `referee/rr_control.txt` |
| `cd referee; python3 audit_records.py ../data` | referee's audit of the result tables | 1 s | `referee/audit_records.txt` |

The first run of `rankone.py M` also computes which character orbits carry sections (about 1 min for M = 6) and caches
them in `out/`. These are the `orb` column of `../../nine/genus-one/data/scan_m*_n0_p524287.json`.

## Omitted files

| omitted | how to regenerate |
|---|---|
| `out/amb_m*_n*_p524287.npz` (kernels of the ambient spaces, up to 42 MB) | created automatically by `twist.py`, `rr_check.py`, `cover_tau.py` and the pair scripts on first use |
| `out/reps_m*_n*_p524287.json`, `out/rankone_*.json`, `out/support_m6_p524287.json` | `python3 rankone.py M`, `python3 rankone_support.py 6` |
| `out/clique_m6_p524287_*.sing` (58 files) | `python3 rankone_support.py 6`; the same systems are combined in `data/cliques_m6.sing` |
| joint systems for {0,4} (5.2 MB) and {0,6} (2.2 MB) of the index-2 test | `python3 rankone_pair_support.py 6 0,4`, `... 6 0,6` (40–50 min each; Singular did not finish in 25 min) |
| run logs | the commands above print them |

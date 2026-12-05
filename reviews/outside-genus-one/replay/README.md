# Replay of Theorem G1E: code and results

Code and result tables for the independent replay described in [`REPORT.md`](REPORT.md). The reading note it
follows is [`../REPORT.md`](../REPORT.md). Status: independent replay by an AI agent; no person has read the outside
proof or this replay.

## Requirements

Python ≥ 3.11 (tested with 3.14) with python-flint 0.9.0 and numpy (tested with 2.5.5):

```
python3 -m pip install python-flint==0.9.0 numpy
```

No Sage, PARI/GP or Singular is needed. All commands run from this folder, single-threaded. The tensor data are in
[`data/`](data/SOURCE.md); `mylib.py` checks their sha256 on every load.

## Files

| file | part of the report | what it does |
|---|---|---|
| `mylib.py` | all | loads the nine tensors `pp_1..pp_9` from `data/new24_exact.json` (sha256 checked) |
| `p1_regularity.py` | part 2 (P1) | order of each tensor along each of the 18 divisors, by pull-back to explicit local coordinates |
| `p1_validate_omega4.py` | part 2, validation | the same test on Carlson's ω₄ and ω₄⁶ (regular) and on two non-regular controls |
| `minors.py` | part 3 | rows (N; N_x + uN_y; N_u) on a line, combinations M_j = det((N; a; b)C_j) of 3×3 minors (own matrices C_j) |
| `localdata.py` | part 3, lower bounds | exact contents, centres (from the fibre gcd), Newton chains and λ's at the 13 special points |
| `upper.py` | part 3, upper bound | R₀ⱼ modulo an NTT prime (evaluation at roots of unity), homogeneous gcd, orders at the special points |
| `certify_line.py` | part 3 | both sides of the squeeze on one line y = c₁x + c₀ |
| `slopes.py` | part 3 | the good integer slopes of the pencil y = c(x − 2) + 5 |
| `spec_run.py`, `check_spec.py` | part 3, Lemma D | exact local data along the pencil; comparison of every slope with c = −2 |
| `controls.py` | part 4 | planted curves: the squeeze for the forms pulled back by an affine non-symmetry |
| `restrict_ranks.py` | part 4 | rank of the nine forms restricted to the curves over each special line |
| `data/` | — | `new24_exact.json` (outside project, Apache 2.0, unmodified), its `LICENSE`, `SOURCE.md` |
| `results/` | — | the result tables cited in the report (below) |

## Commands, expected output, time

Times are wall-clock on one core of a shared desktop.

| command | expected output | time |
|---|---|---|
| `python3 p1_validate_omega4.py` | `omega_4 -> REGULAR`, `omega_4^6 (degree 24) -> REGULAR`, both `CONTROL` lines `NOT REGULAR (min -2)` | seconds |
| `python3 p1_regularity.py` | 18 rows `[0, 0, 0, 0, 0, 0, 0, 0, 0]`; `VERDICT: REGULAR (all orders >= 0 at all 18 divisors)` | 30–40 s |
| `python3 p1_regularity.py --perturb=pp_2:10:13,23:1` (also `pp_7:0:4,28:-1`, `pp_1:24:7,5:1`) | `NOT REGULAR (min order -72)` (resp. −64, −24) | 30–40 s each |
| `python3 restrict_ranks.py` | ranks: centre line `1`; `alpha=0`, `beta=0`: `0`; edge cells `3`; corner cells `8`; `alpha=±beta`: `6`; the two control lines `9` | 35 s |
| `python3 certify_line.py 7 3 --primes=2013265921` | per-point table 2809 ×4, 2539 ×4, 2565, 295, 5, 5, 2922; `sum of min(lambda_01, lambda_02) = 27184`; `D_p = 27184`, `NON-SPECIAL gcd degree 0`; `CERTIFIED` | about 1 min |
| `python3 certify_line.py -2 9 --primes=2013265921,469762049` | the same at both primes (the reference slope c = −2 of the pencil) | about 1.5 min |
| `python3 certify_line.py -2 9 --primes=998244353 --cseed=1` | the same with the second set of matrices | about 1 min |
| `python3 controls.py 7 3 2 1 1 1 -3 2` | `lower 2918 vs upper 27184 -> NOT CERTIFIED (deficit 24266)`; at the moved points orders 2809 ×4, 2539 ×4, 2565, 295, 5, 5; `gcd degree 24262 = moved affine total 24262 + remaining 0` | about 1.5 min |
| `python3 spec_run.py spec 0 1 560` then `python3 check_spec.py spec --csv=sweep_lambdas.csv` | every point `identical at 560 slopes ... -> OK`; `sum of generic lower bounds: 27184; all points OK: True` | 5–17 s per slope, growing with \|c\|: about 2 h on one core for all 560 slopes. To split the work over k processes, run `python3 spec_run.py spec i k 560` for i = 0..k−1. Restartable. |

A pencil line has c₁ = c and c₀ = 5 − 2c. The primes must be the NTT primes listed in `upper.PRIMES`.

## Results (`results/`)

| file | content | regenerate with |
|---|---|---|
| `regularity.txt` | minimum order per divisor and tensor | `python3 p1_regularity.py` |
| `omega4_validation.txt` | validation on ω₄ | `python3 p1_validate_omega4.py` |
| `restriction_ranks.txt` | restriction ranks along the special lines | `python3 restrict_ranks.py` |
| `lines.txt` | the eleven (line, prime, matrices) squeezes of the report, one row each | one `python3 certify_line.py c1 c0 --primes=p [--cseed=1]` per row |
| `planted_control.txt` | the planted-curve control | `python3 controls.py 7 3 2 1 1 1 -3 2` |
| `sweep_check.txt` | Lemma D check over 560 slopes | `python3 check_spec.py spec` after the full `spec_run.py` |
| `sweep_lambdas.csv` | λ₀₁/λ₀₂ at the 13 points for each of the 560 slopes | `python3 check_spec.py spec --csv=sweep_lambdas.csv` |

**Not included:**
- the 560 per-slope JSON files of the sweep (2.2 MB, folder `spec/`): regenerate with `python3 spec_run.py spec 0 1 560`;
- the per-line JSON outputs: regenerate with `--out=file.json` on `certify_line.py` or `controls.py`;
- run logs.

## Check run from this folder

Every script was run once from this folder with the relative paths above. The full runs were `p1_validate_omega4.py`,
`p1_regularity.py` (plain and with one perturbation), `restrict_ranks.py`, `slopes.py`,
`certify_line.py 7 3 --primes=2013265921`, `certify_line.py -2 9 --primes=2013265921,469762049` and `controls.py`.
The sweep ran at reduced size (`spec_run.py` on the first 4 slopes, then `check_spec.py` on them, which reports the
4 slopes identical and, correctly, too few for Lemma D). The full 560-slope sweep in `results/` was produced by the
same `spec_run.py`, split over several processes and restarted, before the code was moved into this folder.

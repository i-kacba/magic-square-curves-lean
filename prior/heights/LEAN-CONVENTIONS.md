# Lean and CI conventions of effective-heights-lean

For our Lean track: how the sister project [effective-heights-lean][repo] (commit `3e0565b`) sets up
Lean, CI, the axiom audit and its status levels. Our repository already copies its `lean-toolchain`,
`lakefile.toml` and `.github/workflows/lean.yml`; the workflow runs `scripts/check.sh`, which our
repository does not have yet, so CI fails until it exists.

## Toolchain and Mathlib

- `lean-toolchain`: `leanprover/lean4:v4.33.1`.
- `lakefile.toml` (TOML, not `lakefile.lean`): one `[[require]]` of Mathlib by tag, `rev = "v4.33.1"`,
  one `[[lean_lib]]`, `defaultTargets` set to that library.
- `lake-manifest.json` pins Mathlib at `0df444a360eaa60ab8c11dca51a86af692955474` (tag `v4.33.1`); the
  manifest is committed. `lake exe cache get` fetches the cache.
- Lean files use the module system of this Lean version: `module`, `public import Mathlib....`, then
  `@[expose] public section` and a `namespace` per topic (e.g. `EffectiveHeights.Squares22`).
- `.gitignore`: `.lake/`, `.build/`, `.lean-check/` (local outputs of standalone files), Python caches.

## CI

[`.github/workflows/lean.yml`][ci]: on every push, `actions/checkout@v6`, then `leanprover/lean-action@v1`
with `build: false` and `use-mathlib-cache: true`, then `nice -n 19 scripts/check.sh`. Read-only
permissions.

## The check script

[`scripts/check.sh`][check] (Bash, `set -euo pipefail`, `LEAN_NUM_THREADS=1`, prepends `~/.elan/bin` to
`PATH`; optional `--update`):

1. Fails if `sorry`, `admit` or `native_decide` occurs in any `.lean` file of the library or `scripts/`.
2. `lake build --wfail <Library>` (warnings are errors).
3. Builds a temporary `Audit.lean` with `import <Library>` and one `#print axioms` per declaration named
   in the first, backticked column of the table in `<Library>/INDEX.md`; runs it with `lake env lean`.
4. Fails on any axiom other than `propext`, `Classical.choice`, `Quot.sound`.
5. Diffs the result against the committed `<Library>/AXIOMS.md`; `--update` rewrites that file. So adding
   a result means: add a row to `INDEX.md`, run `scripts/check.sh --update`, commit both.

`INDEX.md` columns: `Lean declaration | Statement | Level | Named hypotheses`, with levels
`Lean-verified` or `Lean-verified modulo named hypotheses`.

## Named hypotheses and compiler trust

- Deep inputs (canonical heights, Mordell–Weil, reduction maps) enter as explicit `structure`s of
  hypotheses passed as arguments (e.g. `HeightInputs22`, `ShortRowHeightInput` in
  `EffectiveHeights/SquaresRankTwo/`), never as `axiom`s; the theorem's statement shows them, and the
  README says what each contains.
- `native_decide` is banned from the audited library. Finite checks that need it live in standalone files
  outside the library (`squares/lean/`), built separately, and are labelled "with compiler trust" in the
  README; kernel-checkable replacements are preferred and later moved into the library.
- Kernel limits are reported honestly (e.g. "kernel checking at bound 5 exceeded 3 GiB").

## Status levels in the README

Strongest first: **Lean** (kernel-checked, no `sorry`, standard axioms only); **Lean mod H**; **Refereed**
(written proof checked by an independent agent of the same attack); **Prior** (stated in an earlier
attack, not counted as refereed until re-checked); **Numerical**; **Conditional**; **Open**. Each status
row says what exactly is refereed and what was not checked. Ours (README) uses the same scale with
"unrefereed" and "computed" in place of "Prior" and "Numerical".

## Commit messages

Small commits straight to `main`. Subject: `<Topic>, <part or scope>: <result> (<status>)`, for example
`Squares, sector (2,3): the sub-power count is refereed (adversarial review, no defect)` or
`Squares of squares, part 6: quartic contact calculation and low-genus census through plane degree five
(unrefereed)`. No body beyond the attribution trailer. Status changes (a referee's verdict) get their own
commit.

## Board definitions to reuse

`EffectiveHeights/SquaresRankTwo/Board.lean` defines `offset : Fin 3 → ℤ` (`i ↦ i − 1`),
`cell m D S i j = m + offset i * S + offset j * D` (our convention), `Primitive`, and an oriented
`Board` structure (positive roots, `root i j ^ 2 = cell …`, injectivity of cells).
`EffectiveHeights/Squares.lean` has the halving identities (`congruent_tangent`) for a square progression.
Both are Apache-2.0 and may be copied with credit.

[repo]: https://github.com/i-kacba/effective-heights-lean/tree/3e0565b9665857be23b8927b15edd0d86205c9d8
[ci]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/.github/workflows/lean.yml
[check]: https://github.com/i-kacba/effective-heights-lean/blob/3e0565b9665857be23b8927b15edd0d86205c9d8/scripts/check.sh

# Computer-algebra tools

The computations in this repository use Sage, Singular and PARI/GP. This folder rebuilds
that environment from scratch, user-locally and without root, on Linux x86-64.

## Install

```sh
TOOLS_PREFIX=/path/to/tools nice -n 19 tools/setup.sh
```

`setup.sh` writes only inside `TOOLS_PREFIX`. It needs `curl`, `sha256sum` and about 8 GB of
disk space (5.4 GB of environment plus the package cache, which `TOOLS_PREFIX/mamba/pkgs` keeps
and you can delete afterwards). On a fast connection it takes about two minutes. It

1. downloads micromamba 2.10.0 from its official GitHub release and checks the pinned SHA-256;
2. creates two conda-forge environments from the explicit lockfiles in this folder, which pin
   every package by exact URL and MD5:
   - `env` from `sage-linux-64.lock`: Sage with its own Singular, GAP, PARI, maxima and mwrank;
   - `env-pari` from `pari-linux-64.lock`: a stand-alone PARI/GP for the command-line `gp`;
3. installs `wrapper.sh` as `TOOLS_PREFIX/bin/_run` and links every tool name to it.

Call the tools by their full path, for example `TOOLS_PREFIX/bin/sage script.sage`. The wrapper
activates the right environment, defaults `OMP_NUM_THREADS` and `OPENBLAS_NUM_THREADS` to 1 and
points `HOME`, `DOT_SAGE` and the `XDG_*` directories into `TOOLS_PREFIX/state`, so the tools
leave nothing in your real home directory.

| Command | Program | Version |
|---|---|---|
| `sage` | SageMath | 10.10 (Python 3.13.18) |
| `sage-python` | Sage's Python interpreter (`import sage.all`) | 3.13.18 |
| `Singular` | Singular | 4.4.1p5 |
| `gp` | PARI/GP, stand-alone, single-threaded build | 2.19.1 |
| `gap` | GAP, with the `gap-defaults` packages | 4.15.1 |
| `mwrank` | eclib | 20250627 |
| `maxima` | Maxima | 5.50.0 |

Sage pins its own libraries: inside Sage, PARI is 2.17.4 (cypari2 2.2.9) and GAP is 4.15.1.
Sage's Singular interface uses the same Singular 4.4.1p5 as the `Singular` command.

Macaulay2 is not included. It has no conda-forge package and no official build that installs
on Linux without root. Singular covers the same needs here: Gröbner bases, primary
decomposition, elimination, normalisation and genus.

## Checks

`checks/` holds one smoke test per program. Each run takes a few seconds.

```sh
TOOLS_PREFIX/bin/Singular -q tools/checks/singular_check.sing   # genus, absolute factorisation, primdecGTZ, elimination
TOOLS_PREFIX/bin/sage tools/checks/sage_check.sage             # rank/generators, curve genus, Riemann-Roch, #X(F_p), LLL, GAP
TOOLS_PREFIX/bin/gp -q tools/checks/gp_check.gp                # ellrank, ellsaturation, ellcard, hyperellratpoints
```

Expected key output: the curve y² = x³ − 49x has rank 1, generator (25, 120) and torsion order 4.
The intersection x₁² + x₂² = 2x₀² = x₃² + x₄² in P⁴ has 36, 64, 144 and 196 points over
F₅, F₇, F₁₁ and F₁₃, and Sage and a brute-force count agree on every one.

## Remote runs

Longer jobs were also run on a separate Apple-silicon machine. A job directory is copied
there, the command runs inside it under `nice`, and new or changed files are copied back.
That machine had an osx-arm64 environment with the same versions (Sage 10.10, Singular 4.4.1,
PARI/GP 2.19.1) and a Python 3.14 with sympy, python-flint and cypari2. The Linux lockfiles in
this folder do not apply there, so those versions were pinned by number. The three checks
above give identical output on both machines. Results do not depend on where a job ran.

## Pitfalls

- Sage's `Curve(F).genus()` and Singular's `genus` assume that the curve is irreducible over the
  algebraic closure. `sage_check.sage` shows a quartic that is irreducible over Q but splits into
  two conics over Q(√2); for that curve `genus()` returns −1. Check absolute irreducibility first,
  with `absFactorize` in Singular or by factoring over a splitting field in Sage.
- PARI's stack is 8 MB by default. For large computations, set `default(parisizemax, "2G")` in
  `gp`, or call `pari.allocatemem` in Sage.

## Updating

To change versions, create a fresh environment with new specs, export it with
`micromamba env export -p <env> --explicit --md5 > tools/<name>-linux-64.lock`, and update the
version table above.

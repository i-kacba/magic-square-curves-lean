# Source of `new24_exact.json`

`new24_exact.json` is copied **unmodified** from the outside project
[drew2apps/magic-square-of-squares-lean](https://github.com/drew2apps/magic-square-of-squares-lean), tag `v0.8.5`,
commit `3aa8602633515b38c057c91e320774ae90605a91` (4 December 2026), path
`experiments/research-pairing/round17/round17_tensor_scan/new24_exact.json`. That project's `CITATION.cff` names
Drew Carlson as its author. As its first line says, the file was written by an AI model and has not been read by a
person.

- Licence: Apache License 2.0, the licence of that repository. A copy of its `LICENSE` file is in this folder
  (`LICENSE`). No `NOTICE` file exists there.
- sha256: `5f7b4a7c29d571491b01251af45932cadddef6e846efffbf7fbd4de9ff0639f5` (3,082,422 bytes). `mylib.py` checks
  it on every load and stops if it differs.
- Content: integer coefficients of the polynomials Q_k of the tensors `pp_1`..`pp_9` (and others not used here);
  the tensor is Σ_k W_k Q_k dx^k dy^(24−k) / D¹², with W_k and D as in the file's header line.

To fetch it again and verify it:

```
curl -sSfLO https://raw.githubusercontent.com/drew2apps/magic-square-of-squares-lean/3aa8602633515b38c057c91e320774ae90605a91/experiments/research-pairing/round17/round17_tensor_scan/new24_exact.json
sha256sum new24_exact.json   # must print 5f7b4a7c29d571491b01251af45932cadddef6e846efffbf7fbd4de9ff0639f5
```

Only this data file is taken from the outside project. None of its code was run or copied.

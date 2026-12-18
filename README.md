# KenKen Blitz — Fastest Exact Solver in Python 3.13

[![make.fun](https://make.fun/badge/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b.svg)](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)
[![Rank](https://make.fun/badge/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b/Past-Tang/algo-kenken-blitz/rank.svg)](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)
[![Reward](https://make.fun/badge/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b/Past-Tang/algo-kenken-blitz/reward.svg)](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b)

Pure Python 3.13 (standard library only) exact solver for the [KenKen Blitz: Fastest Exact Solver in Python 3.13](https://make.fun/bounty/u-anhtan7d123-kenken-blitz-fastest-exact-solver-in-1db7f43b) competition (`N ∈ {4, 5, 6}`, cage sizes `1..6`, operators `=`, `+`, `-`, `*`, `/`, batches up to `T = 500`).

## Architecture

The solver (`main.py`) combines zero-bloat startup with a 3-stage hybrid exact engine:

1. **Zero-Bloat Startup & Lazy Caching**
   - Imports only `gc` and `os` (`gc.disable()` removes cyclic GC jitter), parses input bytes directly (`splitlines()` + ASCII byte offsets), and fast-paths all-singleton grids without entering the search loop.
   - Grid geometry, prime-exponent factorizations over `{2, 3, 5}`, multiplicative feasibility masks, and unified 64-entry 2-cell arc-consistency tables (`-`, `/`, `+`, `*`) are lazily cached on first use.

2. **Stage 1 — Bitmask Domain Propagation & Exact Small-Cage GAC**
   - Every cell domain is a 6-bit mask (`0..63`, CPython immortal small ints).
   - Dirty queues (`q_mask`, `dirty_cages`, `dirty_rows`, `dirty_cols`) drive iterative fixed-point propagation:
     - **Unified 2-cell arc consistency (`O(1)` lookup)** for `-`, `/`, `+`, `*` (including `k ≥ 3` cages reduced to 2 unassigned cells).
     - **Exact 3-cell GAC** for 3-unassigned `+` and `*` cages with inline same-row/same-column distinctness.
     - **Tight arithmetic & prime-exponent bounds** for `4..6`-cell cages: min/max range clamping for `+`, and exact `{2, 3, 5}` exponent feasibility + count-forced/banned filtering (`5`, `{3, 6}`, and `v₂` range bounds) for `*`.
     - **Bit-parallel hidden singles** across dirty rows and columns (`o |= mc`, `t |= o & mc`, `h = (o ^ t) & line_free`).

3. **Stage 2 — Budgeted Iterative MRV + Bivalue Line-Digit Cell-DFS**
   - Branches up to a tight node budget (`30` nodes) using in-place last-branch state reuse, MRV with smallest-cage tie-breaking, and 2-way bivalue `(row, digit)` / `(col, digit)` branching whenever no bivalue cell exists.
   - Solves standard, 2-cell-heavy, `*`-heavy, and medium 6×6 puzzles with zero tuple enumeration.

4. **Stage 3 — Bit-Parallel Exact Cover (Algorithm X) Fallback**
   - Any high-backtrack or large-cage puzzle exceeding the Cell-DFS budget restarts from the propagated root in a bit-parallel exact-cover solver (`_solve_dlx`) over cage columns and remaining `(row, digit)` / `(col, digit)` columns, with lazy row-clash memoization and unit-column forced propagation.

## Verification & Benchmarks

- **Oracle & Fuzz Verification**: Verified `100%` exact (`0` errors) against an independent full-rule verifier and solution-counting oracle across all `330` public dev puzzles (`ex1`, `p1`, `p2`), `540` synthetic hidden-profile puzzles across 12 archetypes (4×4–6×6, large 4–6 cages, no-single-cell, repeated-digit cages, `*`-heavy, all-singleton), and a `500`-puzzle max-`T` stress batch (`169.9 ms` wall vs `2,000 ms` limit).
- **Speedup vs Reference Solver** (Windows Python 3.13, `python3.13 -P -s`):
  - `p1-practice.in` (`T=234`): `32.9 ms` net subprocess CPU vs `83.4 ms` ref (`2.53x` subprocess, `3.8x` in-process).
  - `p2-practice.in` (`T=90`): `25.7 ms` net subprocess CPU vs `77.4 ms` ref (`3.01x` subprocess, `4.6x` in-process).
  - `500`-puzzle max-`T` stress batch: `119.5 ms` net subprocess CPU vs `577.8 ms` ref (`4.84x`).
  - `540`-puzzle hidden-profile suite (in-process): `120.6 ms` vs `582.7 ms` ref (`4.83x`).

## Usage

```bash
MAKEFUN_INPUT_DIR=/path/to/input MAKEFUN_OUTPUT_DIR=/path/to/output python3 -P -s main.py
```

## License

[MIT](LICENSE)

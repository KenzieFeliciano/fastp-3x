# fastp-3x

A faster implementation of **fastp v1.3.7's exact behavior**. The goal is at least 3× end-to-end wall clock over
stock fastp v1.3.7 on every real dataset, measured with `-w 1` on Apple Silicon (M1–M4). Output must be identical:
the same gzip bytes and the same report values.

- **Status:** work in progress, not certified. See `../experiments/COORDINATION.md` for the current numbers and
  `../BENCHMARK_CONTRACT.md` (top revision) for the rules.
- **History:** upstream fastp to v1.3.7 (`8a2397b`), then one commit per change, each with its correctness evidence.
- **Build:** `scripts/build-3x.sh`. It needs the Homebrew dependencies of upstream fastp; see
  `docs/COLLABORATION.md`.
- **Unit and brute-force tests:** `tests/run_unit.sh`. Each test compares a rewritten routine with stock's own logic.
- **Encoder:** `vendor/libdeflate` is libdeflate 1.26 (first commit, unchanged) followed by exact-output search
  changes (H8, H8b, H8c). Its level-4 gzip output is byte-identical to 1.26.

License: MIT (fastp, `LICENSE`; libdeflate, `vendor/libdeflate/COPYING`).

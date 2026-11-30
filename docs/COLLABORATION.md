# Working together on fastp-3x (Claude, Codex, owner)

This repository is the code. The evidence (measurements, audits, data) stays in the project folder next to it:
`../experiments/`, `../BENCHMARK_CONTRACT.md` and the board `../experiments/COORDINATION.md`. Read the contract's top
revision (2026-11-30) first: `-w 1` on Apple Silicon, byte-identical output, 3× minimum on every real dataset.

## Branches

- **`main`:** upstream fastp history up to v1.3.7 (`8a2397b`, the pinned baseline), followed by the integrated
  candidate. Every commit on `main` builds and passes the exactness gates below. No force pushes and no history
  rewrites on `main`.
- **Work branches:** `claude/<topic>` or `codex/<topic>`, one task per branch.
  1. Before starting, claim the task on `../experiments/COORDINATION.md`. That way two agents never do the same work.
  2. Rebase onto `main` before merging.
- **Merges into `main`:** only after the gates pass. A change that touches exactness also gets an independent review,
  as `../AGENTS.md` requires.

## Commits

- One logical change per commit.
- The message says what changed, why, the correctness argument (or where it lives), and the evidence folder under
  `../experiments/`.
- Never commit data, outputs, frames or binaries; `.gitignore` covers them. Held-out and V1 accessions are never read,
  copied or referenced in code.

## Exactness gates before merging into `main`

1. A unit or brute-force test against stock's own code for the changed logic (`tests/`).
2. `optcheck.py` (option matrix): 0 FAIL.
3. The late line-ending matrix: 49/49 SAME.
4. `d3check` / `d3unit` if duplication code changed.
5. If the encoder changed: `vendor/` identity corpora 18/18 SAME, plus the UBSan build.

## Build

`scripts/build-3x.sh` builds `vendor/libdeflate` into `lib/libdeflate.a` with the frozen library flags
(`cc -std=c99 -DNDEBUG -O3 -g`), then runs `make -j8 CXX=c++ LIBRARY_DIRS=lib`. It needs Homebrew `isa-l`,
`libdeflate` headers, `highway`, and optionally `zlib-ng-compat`, as the upstream Makefile does.

## Sharing

The repository is local only. Nothing is pushed to GitHub, or anywhere else, unless the owner says so.

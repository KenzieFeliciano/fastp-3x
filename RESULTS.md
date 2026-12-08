# Benchmark results

## S1 independent reproduction

On DRR030722 (single-end), F27 and unchanged fastp v1.3.7 ran on the same ARM64 Linux guest on Apple Silicon, with the guest confined to CPU 0. Both used `-w 1 -z 4` with one warm-up per executable and seven alternating timed pairs. The two builds used equivalent GCC 13.3 release flags.

| Measure | Stock | F27 | Speedup |
| --- | ---: | ---: | ---: |
| Median wall time | 161.887 s | 52.778 s | **3.067×** |
| Median process CPU time | 161.720 s | 52.484 s | **3.081×** |

The lowest matched wall-clock ratio was 3.046×. The auditor's scoped certification covers the S1 CPU result. All 16 invocations, including warm-ups, passed gzip validity and matched the pinned gzip hash and JSON report values. A separate untimed S1 pair also matched the saved HTML reports, including displayed duplication. The timed runs checked that HTML existed and did not retain it for value comparison. [Timing data](evidence/s1-timing.json) · [Retained report comparison](evidence/s1-reports.json)

## The remaining gap

S2, S3 and S7 still limit the all-dataset objective. Two matched S3 development comparisons with the earlier F19 candidate measured 1.964× and 1.951× wall speedup. Those values describe that candidate and setup. The final candidate and held-out performance matrix are pending. [S3 development data](evidence/s3-diagnostic.json)

The stock pin for these comparisons is fastp v1.3.7 (`8a2397b6628ae14127efdb7566f67fc05f9aea56`) with libdeflate 1.26 at level 4. See the [quick start](README.md) for the library source pin and comparison command.

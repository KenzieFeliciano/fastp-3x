# Results

All comparisons are against unchanged fastp v1.3.7 (`8a2397b6628ae14127efdb7566f67fc05f9aea56`), on Apple Silicon. Both programs run with `-w 1`.

> **Status:** development measurements of release candidate F27 (`b601766`). They are not yet audited. The remaining development datasets and the three held-out datasets are still being measured. Every result will be reported, including any below 3×.

## How each dataset is measured

- **One core.** Both programs run in an ARM64 Linux container on the same Mac, confined to CPU 0. This matters because stock fastp's `-w 1` limits only its worker threads, and its reader and writer threads would otherwise spread across cores.
- **Alternating pairs.** Each dataset gets seven stock reference runs, then a warm-up, then seven alternating stock/F27 pairs. The order flips each pair, so background load hits both programs equally.
- **Exact output.** After every run, each output file's SHA-256 and every report value are compared with stock's. A single mismatch invalidates the run.
- **Cross-check.** The same protocol is repeated natively on macOS.

## Uncompressed FASTQ in and out (the goal: ≥3×)

Speedup is the stock median divided by the F27 median.

| Dataset | Reads | Wall clock | CPU time | Outputs identical |
| :- | :- | -: | -: | :-: |
| S3 · DRR090730 (hardest) | MiSeq genome, paired, up to 301 bp | **3.36×** (15.85 s → 4.72 s) | 3.36× | ✓ all runs |
| S4 · DRR540229 | NovaSeq X RNA, paired, 101 bp | **3.40×** | 3.66× | ✓ all runs |
| S2 · DRR354678 | DNBSEQ-G400 genome, paired, 200 bp | **3.54×** | 3.55× | ✓ all runs |
| PE150 · ERR8052157 | NovaSeq RNA, paired, 150 bp | **3.85×** | 4.06× | ✓ all runs |
| S7 · DRR336835 | Ion Torrent amplicon, single-end, 25–584 bp | **5.16×** | 5.22× | ✓ all runs |
| S1 · DRR030722 | HiSeq 2500 RNA, single-end, 36 bp | **7.56×** | 7.94× | ✓ all runs |
| S5, S6, S8, ERR10015301, ERR10000866, SRR1761705, DRR013828, amplicon | | running | | |
| Three held-out datasets | | run once after the candidate is frozen | | |

Native macOS cross-check (CPU time): S3 4.50×, S1 9.06×, S2 5.30×, S7 6.89×, PE150 5.54×.

## gzip output byte-identical to fastp (going further)

Here the *compressed* bytes must also match stock's, which means reproducing every choice made by its compressor (libdeflate 1.26, level 4). Both programs use `-w 1 -z 4`.

### S1 independent reproduction

On DRR030722 (single-end), with the same one-core container and seven alternating timed pairs. Both builds used equivalent GCC 13.3 release flags.

| Measure | Stock | F27 | Speedup |
| --- | ---: | ---: | ---: |
| Median wall time | 161.887 s | 52.778 s | **3.067×** |
| Median process CPU time | 161.720 s | 52.484 s | **3.081×** |

The lowest matched wall-clock ratio was 3.046×. The independent auditor certified this scoped S1 CPU result. All 16 invocations, including warm-ups, passed gzip validity and matched the pinned gzip hash and JSON report values. [Timing data](evidence/s1-timing.json) · [Report comparison](evidence/s1-reports.json)

### The other datasets

PE150 measured about 2.4×, S2 and S7 about 2×, and S3 1.9×. On S3, compression is about 80% of F27's running time, and by Amdahl's law that share caps the overall speedup. About twenty alternative exact-output compressor designs were built and timed. All produced identical output, but a cost model of the best one projects only about 2.85× on S3, even if maintaining its index were free. The paper ([docs/PAPER.md](docs/PAPER.md), Section 4.1) has the details. [Earlier S3 diagnostic data](evidence/s3-diagnostic.json)

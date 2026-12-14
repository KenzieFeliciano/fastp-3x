# Results

All comparisons are against unchanged fastp v1.3.7 (`8a2397b6628ae14127efdb7566f67fc05f9aea56`), on Apple Silicon. Both programs run with `-w 1`.

> **Release candidate F27 (`b601766`).** All 14 development datasets and 3 held-out datasets measured. The held-out datasets were chosen before development, kept out of all tuning, and run once after the release was frozen. Every result is reported as measured. An independent review recomputed every median and ratio from the raw run records, which are in [evidence/results-17-runs.csv](evidence/results-17-runs.csv) (all 748 runs) and [evidence/results-17-summary.csv](evidence/results-17-summary.csv) (medians and ratios per dataset and platform).

## How each dataset is measured

- **One core.** Both programs run in an ARM64 Linux container on the same Mac, confined to CPU 0. This matters because stock fastp's `-w 1` limits only its worker threads, and its reader and writer threads would otherwise spread across cores.
- **Alternating pairs.** Each dataset gets seven stock reference runs, then a warm-up, then seven alternating stock/F27 pairs. The order flips each pair, so background load hits both programs equally.
- **Exact output.** After every run, each output file's SHA-256 and every report value are compared with stock's. A single mismatch invalidates the run.
- **Cross-check.** The same protocol is repeated natively on macOS.

## Uncompressed FASTQ in and out (the goal: ≥3×)

Speedup is the stock median divided by the F27 median.

| Dataset | Reads | One core: stock → F27 (median s) | One core, wall | One core, CPU | macOS, wall | macOS, CPU | Outputs identical |
| :- | :- | -: | -: | -: | -: | -: | :-: |
| S1 · DRR030722 | HiSeq 2500 RNA, single-end, 36 bp | 100.45 → 13.28 | **7.56×** | 7.94× | 12.64× | 9.06× | ✓ all runs |
| S7 · DRR336835 | Ion Torrent amplicon, single-end, 25–584 bp | 39.57 → 7.66 | **5.16×** | 5.22× | 8.63× | 6.89× | ✓ all runs |
| Amplicon · ERR10020246 | MiSeq 16S amplicon, paired | 7.47 → 1.56 | **4.80×** | 4.82× | 6.41× | 5.04× | ✓ all runs |
| S8 · DRR241293 | MiSeq amplicon, paired, 297–301 bp | 40.16 → 10.16 | **3.95×** | 4.26× | 8.01× | 5.68× | ✓ all runs |
| PE150 · ERR8052157 | NovaSeq RNA, paired, 150 bp | 117.84 → 30.59 | **3.85×** | 4.06× | 8.33× | 5.54× | ✓ all runs |
| S6 · DRR066491 | HiSeq 2500 genome, paired, 250 bp | 46.50 → 12.18 | **3.82×** | 3.96× | 6.91× | 5.25× | ✓ all runs |
| ERR10000866 | NextSeq 500 fish genome, paired, 150 bp | 108.68 → 30.18 | **3.60×** | 3.77× | 7.55× | 5.40× | ✓ all runs |
| S2 · DRR354678 | DNBSEQ-G400 genome, paired, 200 bp | 18.44 → 5.21 | **3.54×** | 3.55× | 7.28× | 5.30× | ✓ all runs |
| S5 · ERR10019298 | NextSeq 2000 amplicon, paired, 45–100 bp | 35.08 → 10.14 | **3.46×** | 3.62× | 6.97× | 5.00× | ✓ all runs |
| S4 · DRR540229 | NovaSeq X RNA, paired, 101 bp | 93.23 → 27.39 | **3.40×** | 3.66× | 7.22× | 4.89× | ✓ all runs |
| S3 · DRR090730 | MiSeq genome, paired, up to 301 bp | 15.85 → 4.72 | **3.36×** | 3.36× | 5.39× | 4.50× | ✓ all runs |
| DRR013828 | HiSeq 2000 silkworm RNA, paired, 101 bp | 76.21 → 23.38 | **3.26×** | 3.53× | 5.84× | 4.40× | ✓ all runs |
| ERR10015301 | HiSeq 2500 human RNA, paired, 75 bp | 51.75 → 16.37 | **3.16×** | 3.30× | 6.85× | 4.72× | ✓ all runs |
| SRR1761705 | HiSeq 2500 gut metagenome, paired, variable length | 69.76 → 23.31 | **2.99×** | 3.27× | 5.59× | 4.23× | ✓ all runs |
| *Held out:* DRR053214 | MiSeq marine metagenome, paired, variable length | 3.13 → 0.68 | **4.59×** | 4.62× | 5.69× | 4.71× | ✓ all runs |
| *Held out:* DRR002017 | Genome Analyzer IIx *E. coli* genome, paired, 100 bp | 9.82 → 2.56 | **3.84×** | 3.86× | 7.54× | 5.24× | ✓ all runs |
| *Held out:* ERR3280113 | NextSeq 550 rabbit RNA, paired, variable length | 24.96 → 10.29 | **2.43×** | 2.55× | 3.94× | 3.27× | ✓ all runs |

**Summary.** Geometric mean of the one-core wall-clock speedup over all 17 datasets: **3.80×** (3.87× over the 14 development datasets). 15 of 17 reach 3×. Every output file and report value matched stock on all 748 runs.

**Below 3×.**
- **SRR1761705, 2.99×.** Its CPU-time speedup is 3.27×. In the one-core container fastp-3x waits about 2 s per run for file writes, which stock does not, and two of its seven runs were unusually slow.
- **ERR3280113, 2.43× (held out).** Its CPU-time speedup is also low, 2.55×, so on this dataset fastp-3x saves less work; it is not timing noise. No pairing of runs reaches 3×: even fastp-3x's fastest run took more than a third of stock's slowest. The cause has not been investigated, and because the dataset is held out, the release was not tuned for it.

The macOS columns are the cross-check run natively with `-w 1`, without the one-core container. They differ because, outside the container, both programs' reader and writer threads can run on other cores; they don't replace the one-core result.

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

PE150 measured about 2.4×, S2 and S7 about 2×, and S3 1.9×. On S3, compression is about 80% of F27's running time, and by Amdahl's law that share caps the overall speedup. About twenty alternative exact-output compressor designs were built and timed. All produced identical output, but a cost model of the best one projects only about 2.85× on S3, even if maintaining its index were free. The paper ([docs/PAPER.md](docs/PAPER.md), Section 5) has the details. [Earlier S3 diagnostic data](evidence/s3-diagnostic.json)

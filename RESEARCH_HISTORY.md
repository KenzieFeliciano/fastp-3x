# How the project unfolded

The goal of fastp-3x: make fastp 1.3.7 at least 3× faster on one Apple Silicon CPU core, with every output file and report byte-for-byte identical. [docs/PAPER.md](docs/PAPER.md) explains the result; this is how the work got there.

| When | What happened | What it changed |
| :- | :- | :- |
| October | The 3× target was set for uncompressed FASTQ. The original plan was to speed up adapter matching. | Profiling showed adapter and overlap checks took under 4% of the time. Reading, statistics and compression took most of the rest. |
| Early November | Stock fastp 1.3.7, the compiler and the test datasets were pinned. Repeated alternating runs and exact output checks after every run became the standard. | Results became comparable, and any change that altered an output byte was caught immediately. Unmodified fastp turned out to report slightly different duplication rates across multi-threaded runs, so its single-thread value became the reference. |
| Mid November | Compressed output also had to match fastp's byte for byte. | A custom compressor with smaller but different files was dropped. Work began on a faster compressor that reproduces libdeflate's exact output. |
| Late November | The whole program had to run on one CPU core. | Gains from spreading work across reader, worker and writer threads no longer counted. Every gain had to come from doing less work per read. |
| Early December | Successive versions sped up reading, statistics, adapter search and the exact compressor. | Identical gzip output reached 3.07× on S1 (independently reproduced) and about 2× on the hardest dataset. |
| December | About twenty alternative exact-output compressor designs were built and timed. | All produced identical output, but none reached 3× for gzip on every dataset. A cost model showed why ([write-up, Section 5](docs/PAPER.md#5-why-compressed-output-stops-near-2)). |
| Mid December | The release was frozen, then measured on one core on all 14 development datasets and, once, on 3 held-out datasets. | Uncompressed output: 3.80× geometric mean, 3× or more on 15 of 17, lowest 2.43× on a held-out dataset; identical output on all 17 ([RESULTS.md](RESULTS.md)). |

Release candidate 1 (version 1.3.7-3x.1) is the 27th version of the program. About 100 ideas were tested and ruled out along the way, and every run, failure and rejected idea is kept in the project's research logs.

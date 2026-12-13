# How the project unfolded

fastp-3x started as a semester project: make fastp 1.3.7 at least 3× faster on one Apple Silicon CPU core, with every output file and report byte-for-byte identical. The full story is in [docs/PAPER.md](docs/PAPER.md); this is the short version.

| When | What happened | What it changed |
| :- | :- | :- |
| October | The 3× target was set for uncompressed FASTQ. The original plan was to speed up adapter matching. | Profiling showed adapter and overlap checks took under 4% of the time. Reading, statistics and compression took most of the rest. |
| Early November | Stock fastp 1.3.7, the compiler and the test datasets were pinned. Repeated alternating runs and exact output checks after every run became the standard. | Results became comparable, and any change that altered an output byte was caught immediately. Unmodified fastp turned out to report slightly different duplication rates across multi-threaded runs, so its single-thread value became the reference. |
| Mid November | Compressed output also had to match fastp's byte for byte. | A custom compressor with smaller but different files was dropped. Work began on a faster compressor that reproduces libdeflate's exact output. |
| Late November | The whole program had to run on one CPU core. | Gains from spreading work across reader, worker and writer threads no longer counted. Every gain had to come from doing less work per read. |
| Early December | Successive versions sped up reading, statistics, adapter search and the exact compressor. | Identical gzip output reached 3.07× on S1 (independently reproduced) and about 2× on the hardest dataset. |
| Mid December | The full one-core measurement of uncompressed output began on every development dataset. | Uncompressed output passed 3× on every dataset measured so far, including the hardest ([RESULTS.md](RESULTS.md)). |
| December | About twenty alternative exact-output compressor designs were built and timed. | All produced identical output, but none reached 3× for gzip on every dataset. A cost model showed why ([paper, Section 4.1](docs/PAPER.md#41-why-compressed-output-stops-near-2)). |

Release candidate 1 (version 1.3.7-3x.1) is the 27th version of the program. About 100 ideas were tested and ruled out along the way, and every run, failure and rejected idea is kept in the project's research logs.

# fastp-3x

[![Build](https://github.com/KenzieFeliciano/fastp-3x/actions/workflows/ci.yml/badge.svg)](https://github.com/KenzieFeliciano/fastp-3x/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

**[fastp](https://github.com/OpenGene/fastp) 1.3.7, more than 3× faster on one Apple Silicon core, with byte-for-byte identical output.**

fastp cleans sequencing reads before analysis: it trims adapters, filters low-quality reads and writes a quality report. fastp-3x is a drop-in replacement for fastp 1.3.7. It takes the same options and writes the same output files and reports, down to the last byte. Only the running time changes. Byte-identical output has been verified with fastp's default processing and `-w 1`; see [Compatibility](#compatibility).

> **Release 1.3.7-3x.1.** All 17 datasets have been measured: 14 used during development and 3 held out, run once on the frozen release and never used for tuning. Every result is reported below as measured.

## Install

On an Apple Silicon Mac with [Homebrew](https://brew.sh):

```sh
brew install KenzieFeliciano/fastp-3x/fastp-3x
```

This installs the command `fastp-3x`, so it can sit next to Homebrew's own `fastp`. The first install builds from source and takes a few minutes. To build it yourself, see [Building from source](#building-from-source).

## Quick start

Use it exactly like fastp:

```sh
# single-end
fastp-3x -i reads.fastq -o cleaned.fastq -w 1

# paired-end
fastp-3x -i reads_R1.fastq -I reads_R2.fastq -o cleaned_R1.fastq -O cleaned_R2.fastq -w 1
```

Each run also writes the reports `fastp.html` and `fastp.json`; name them with `-h` and `-j`. Every other option is fastp's own; see [fastp's documentation](UPSTREAM_README.md).

The speedup is largest on uncompressed FASTQ (`.fastq` in, `.fastq` out) with `-w 1`. Gzip input and output (`.fastq.gz`) work too and are also byte-identical, with a smaller speedup (see [Results](#results)).

## Results

Uncompressed FASTQ in and out, `-w 1`. Both programs run in an ARM64 Linux container confined to one core of the same Apple Silicon Mac (M2 Pro). Each dataset gets seven alternating stock/new pairs, and every run's output is checked against stock's.

| Dataset | Reads | One core, wall clock | One core, CPU time | Outputs identical |
| :- | :- | -: | -: | :-: |
| S1 · DRR030722 | HiSeq 2500 RNA, single-end, 36 bp | **7.56×** | 7.94× | ✓ |
| S7 · DRR336835 | Ion Torrent amplicon, single-end, 25–584 bp | **5.16×** | 5.22× | ✓ |
| Amplicon · ERR10020246 | MiSeq 16S amplicon, paired | **4.80×** | 4.82× | ✓ |
| S8 · DRR241293 | MiSeq amplicon, paired, 297–301 bp | **3.95×** | 4.26× | ✓ |
| PE150 · ERR8052157 | NovaSeq RNA, paired, 150 bp | **3.85×** | 4.06× | ✓ |
| S6 · DRR066491 | HiSeq 2500 genome, paired, 250 bp | **3.82×** | 3.96× | ✓ |
| ERR10000866 | NextSeq 500 fish genome, paired, 150 bp | **3.60×** | 3.77× | ✓ |
| S2 · DRR354678 | DNBSEQ-G400 genome, paired, 200 bp | **3.54×** | 3.55× | ✓ |
| S5 · ERR10019298 | NextSeq 2000 amplicon, paired, 45–100 bp | **3.46×** | 3.62× | ✓ |
| S4 · DRR540229 | NovaSeq X RNA, paired, 101 bp | **3.40×** | 3.66× | ✓ |
| S3 · DRR090730 | MiSeq genome, paired, up to 301 bp | **3.36×** | 3.36× | ✓ |
| DRR013828 | HiSeq 2000 silkworm RNA, paired, 101 bp | **3.26×** | 3.53× | ✓ |
| ERR10015301 | HiSeq 2500 human RNA, paired, 75 bp | **3.16×** | 3.30× | ✓ |
| SRR1761705 | HiSeq 2500 gut metagenome, paired, variable length | **2.99×** | 3.27× | ✓ |
| *Held out:* DRR053214 | MiSeq marine metagenome, paired, variable length | **4.59×** | 4.62× | ✓ |
| *Held out:* DRR002017 | Genome Analyzer IIx *E. coli* genome, paired, 100 bp | **3.84×** | 3.86× | ✓ |
| *Held out:* ERR3280113 | NextSeq 550 rabbit RNA, paired, variable length | **2.43×** | 2.55× | ✓ |

Geometric mean over all 17: **3.80×** (one core, wall clock). 15 of 17 datasets are at 3× or more. SRR1761705 is just under, at 2.99×. ERR3280113, a held-out dataset, is at 2.43×; its CPU-time speedup is also lower (2.55×), so fastp-3x saves less work on that dataset rather than being slowed by timing noise. Without the one-core container, on a normal macOS run with `-w 1`, every dataset is 3.9× or more by wall clock and 3.2× or more by CPU time.

In everyday terms, at the typical speedup a job that took an hour takes about 16 minutes, with the same result files. Raw timings, the measurement protocol and the gzip results are in [RESULTS.md](RESULTS.md).

**Gzip output.** When the *compressed* bytes must also match fastp's, the speedup is 3.08× on S1 and about 2× on S3. Matching fastp's exact compressed bytes means repeating every choice its compressor makes; [the write-up](docs/PAPER.md) explains why that limits the gain.

## Verify it yourself

One command builds unchanged fastp 1.3.7 next to fastp-3x, checks that every output file and report value is identical, and times them against each other:

```sh
git clone https://github.com/KenzieFeliciano/fastp-3x && cd fastp-3x
zsh scripts/verify.sh reads_R1.fastq reads_R2.fastq     # or one file for single-end
```

It prints whether the outputs are identical, the median wall-clock and CPU-time speedups, and your machine. Add `--runs 5` for more timing pairs, or `--candidate "$(which fastp-3x)"` to check a Homebrew-installed copy. Results are saved in `.verify/`.

**With an AI assistant:** [VERIFY_WITH_AI.md](VERIFY_WITH_AI.md) has prompts for Claude Code, Codex and similar tools, including one that downloads a public test dataset and runs the whole check. [AGENTS.md](AGENTS.md) gives the assistant the details.

**Timing notes.** For fair numbers, plug in the laptop, turn off Low Power Mode and close heavy apps. macOS can't pin a program to one core, and fastp uses separate reader and writer threads even with `-w 1`, so the CPU-time speedup is the closest native measure of one-core work. The published numbers come from a container limited to one core (`--cpuset-cpus=0`). Other Macs may see somewhat different speedups; the output is the same everywhere.

## How it works

The speedup comes from doing less work per read, not from using more cores:

- **Reading in place.** Reads are parsed where they sit in memory, and line endings are found 64 bytes at a time with ARM NEON vector instructions, instead of copying each line and scanning it one character at a time.
- **Counting once.** Per-position quality statistics are counted once, and the after-trimming numbers are derived by subtracting what was removed.
- **Cheaper adapter search.** Candidate adapter positions are screened 16 at a time, and only the survivors get fastp's full comparison. A search that fastp repeated up to about 145 times per read is done once.
- **Exact gzip output.** A faster compressor whose output is byte-identical to libdeflate 1.26 at level 4, fastp's default.

Every shortcut skips only work whose answer is already known; when it isn't sure, it hands the decision to fastp's original code. Each change is a separate commit on top of fastp 1.3.7, so `git log 8a2397b..` shows them one at a time. The rewritten routines have unit and brute-force tests that compare them with fastp's own logic (`zsh tests/run_unit.sh`). [docs/PAPER.md](docs/PAPER.md) explains each idea in plain language.

## Compatibility

| | |
| :- | :- |
| **Tested on** | Apple Silicon Macs (macOS) and ARM64 Linux (in a container on the same Mac) |
| **Other platforms** | Intel/AMD (x86-64) is not supported yet. The code has fallbacks, but they are untested and the fast paths are ARM-specific. |
| **Options** | Accepts every fastp 1.3.7 option. Speed and byte-identical output were verified with default processing (adapter trimming, quality filtering, duplication analysis) and `-w 1`. Where a fast path doesn't apply, fastp's original code runs, but other options haven't been tested exhaustively. |
| **Compressed files** | All speedups were measured with uncompressed input and output. Workflows that read or write `.gz` files spend more of their time on compression, so their speedup will be lower. |
| **Threads** | `-w 1` is the verified setting. More threads work, but byte-identical reports can't be checked there: unmodified fastp's own duplication rate varies slightly from run to run with several threads. |
| **Environment** | Variables starting with `FASTP_` are development switches (turning off single optimizations, diagnostics, test hooks). They aren't a supported interface; leave them unset. `verify.sh` and `check.py` clear them. |
| **Upstream** | Based on fastp 1.3.7. Homebrew and Bioconda now ship fastp 1.4.0, so compare against 1.3.7. |

## Building from source

On an Apple Silicon Mac with the Xcode Command Line Tools and [Homebrew](https://brew.sh):

```sh
brew install pkgconf isa-l highway zlib-ng-compat
zsh scripts/build-3x.sh -j8 INCLUDE_DIRS=vendor/libdeflate
./fastp --version        # fastp 1.3.7
```

The script builds the bundled compressor (`vendor/libdeflate`) and then fastp. The program is `./fastp`; copy it anywhere on your `PATH`.

### Comparing step by step

`scripts/verify.sh` does all of this for you. To do it by hand, build unchanged fastp 1.3.7 from this repository's history (commit `8a2397b`, upstream's `v1.3.7` tag):

```sh
brew install libdeflate
git worktree add ../fastp-stock 8a2397b
(cd ../fastp-stock && make -j8 CXX=c++)
python3 scripts/check.py --stock ../fastp-stock/fastp --candidate ./fastp \
  --r1 reads_R1.fastq --r2 reads_R2.fastq --out comparison
```

`check.py` prints `PASS` or `FAIL` and writes `comparison/comparison.json`. It compares each output file's SHA-256, every JSON report value and the HTML report (after removing the command line and timestamps). Add `--gzip` to compare gzip output (`-z 4`). For that, stock must be linked against libdeflate 1.26, the version fastp 1.3.7 was measured with; Homebrew now ships a newer one. `verify.sh` handles this by building stock against the official 1.26 release.

## Repository map

| Path | What it is |
| :- | :- |
| `src/` | fastp source, with the changes |
| `vendor/libdeflate/` | libdeflate 1.26 plus the exact-output compressor changes |
| `scripts/build-3x.sh` | build script |
| `scripts/verify.sh` | one-command build, correctness check and timing |
| `scripts/check.py` | stock-vs-new correctness comparison |
| `tests/` | unit and brute-force tests for the rewritten routines |
| `evidence/` | timing and report-comparison data behind RESULTS.md |
| `docs/PAPER.md` | the project write-up |
| `RESULTS.md`, `RESEARCH_HISTORY.md`, `CHANGELOG.md` | measurements, how the work unfolded, releases |
| `AGENTS.md`, `VERIFY_WITH_AI.md` | instructions and prompts for AI assistants |

## Citing

If you use fastp-3x, please cite fastp itself ([UPSTREAM_README.md](UPSTREAM_README.md#citations)) and this repository ([CITATION.cff](CITATION.cff)).

## License

MIT, like fastp ([LICENSE](LICENSE)). The bundled libdeflate keeps its own MIT license ([vendor/libdeflate/COPYING](vendor/libdeflate/COPYING)).

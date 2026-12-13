# fastp, over 3× faster on one core

A faster build of [fastp](https://github.com/OpenGene/fastp) v1.3.7, the FASTQ preprocessing tool. On a single Apple Silicon CPU core it processes **uncompressed FASTQ more than 3× faster** than the original. Every output file and every report value is **byte-for-byte identical** to the original's.

It's a drop-in replacement: same command-line options, same output files, same reports. Only the running time changes.

> **Status:** release candidate F27 (`b601766`). Development measurements are below. The remaining development datasets, the three held-out datasets and the independent audit are still in progress, so these numbers are not final.

## Results so far

Plain FASTQ in, plain FASTQ out, `-w 1`. Both programs run in a Linux container restricted to one core of the same Apple Silicon Mac. Each dataset gets seven alternating stock/new pairs, and every output is checked against stock after every run.

| Dataset | Reads | Speedup (median wall clock) | Outputs identical |
| :- | :- | -: | :-: |
| S3 · DRR090730 (hardest) | MiSeq genome, paired, up to 301 bp | **3.36×** | ✓ |
| S4 · DRR540229 | NovaSeq X RNA, paired, 101 bp | **3.40×** | ✓ |
| S2 · DRR354678 | DNBSEQ-G400 genome, paired, 200 bp | **3.54×** | ✓ |
| PE150 · ERR8052157 | NovaSeq RNA, paired, 150 bp | **3.85×** | ✓ |
| S7 · DRR336835 | Ion Torrent amplicon, single-end, 25–584 bp | **5.16×** | ✓ |
| S1 · DRR030722 | HiSeq 2500 RNA, single-end, 36 bp | **7.56×** | ✓ |
| 8 more development datasets | | running | |
| 3 held-out datasets | | after freeze | |

Details, raw timings and the gzip results are in [RESULTS.md](RESULTS.md). The write-up is in [the paper](docs/PAPER.md).

**Going further: gzip output.** When the *compressed* output must also be byte-identical to fastp's, the speedup is 3.08× on S1 and about 2× on the hardest dataset. The paper explains why: matching fastp's exact compressed bytes means repeating every choice its compressor makes.

## Install

On an Apple Silicon Mac with [Homebrew](https://brew.sh), one command:

```sh
brew install KenzieFeliciano/fastp-3x/fastp-3x
```

The command is `fastp-3x`, so it can sit next to Homebrew's own `fastp`. It takes the same options as fastp 1.3.7. The first install builds it from source, which takes a few minutes. To build it yourself instead, see [Build](#build).

## Verify it in one command

```sh
zsh scripts/verify.sh reads_R1.fastq reads_R2.fastq
```

This builds both this version and unchanged fastp v1.3.7, checks that every output file and report value is identical, then times alternating runs with `-w 1` and prints the median speedup and your machine. It takes a few minutes the first time. To check a Homebrew-installed copy, add `--candidate "$(which fastp-3x)"`.

**Using an AI assistant?** [VERIFY_WITH_AI.md](VERIFY_WITH_AI.md) has prompts to paste into Claude Code, Codex or similar, including one that downloads a public test dataset and runs the whole check. [AGENTS.md](AGENTS.md) gives the assistant the details.

## Build

On Apple Silicon macOS, with the Xcode Command Line Tools and [Homebrew](https://brew.sh):

```sh
brew install pkgconf isa-l highway
zsh scripts/build-3x.sh -j1 INCLUDE_DIRS=vendor/libdeflate
./fastp --version        # fastp 1.3.7
```

The script builds the bundled compressor (`vendor/libdeflate`) and then fastp itself.

## Use

Exactly like fastp:

```sh
./fastp -i reads.fastq -o cleaned.fastq -w 1 -j report.json -h report.html
```

For paired-end reads, add `-I reads_R2.fastq -O cleaned_R2.fastq`. All other options are fastp's; see [UPSTREAM_README.md](UPSTREAM_README.md).

## Check it yourself

`scripts/verify.sh` does all of this for you. To do it step by step, you need an unmodified fastp v1.3.7 to compare against. This repository's history contains it (commit `8a2397b`):

```sh
git worktree add ../fastp-stock 8a2397b
brew install libdeflate
(cd ../fastp-stock && make -j8 CXX=c++)
```

Then run both programs on the same input and compare everything they write:

```sh
python3 submission/check.py --stock ../fastp-stock/fastp --candidate ./fastp \
  --r1 reads.fastq --out comparison
```

- For paired-end reads, add `--r2 reads_R2.fastq`.
- To compare gzip output instead (`-z 4`), add `--gzip`. That comparison needs stock built against libdeflate 1.26, the version our measurements pinned.
- `--out` must name a new directory.

The script prints `PASS` or `FAIL` and writes `comparison/comparison.json`. It compares:

- each output file's SHA-256;
- every JSON report value;
- the HTML report, after removing the command line and timestamps.

Both programs' outputs and logs are kept for inspection.

`check.py` is a correctness check, not a benchmark. `scripts/verify.sh` adds the timing: alternating stock/new pairs with `-w 1`, reporting median wall-clock and CPU time. macOS can't pin a program to one core, and both programs use separate reader and writer threads even with `-w 1`, so the CPU-time speedup is the closest native measure of one-core work. The numbers above were measured in an ARM64 Linux container started with `--cpuset-cpus=0`, which allows only one core.

## What changed

The speedup comes from doing less work per read, not from using more cores:

- a FASTQ parser that copies less;
- quality statistics gathered in one pass instead of several;
- cheaper adapter and paired-read overlap searches;
- a faster gzip compressor whose output is byte-identical to libdeflate 1.26 level 4.

Each change is one commit on top of upstream v1.3.7, so `git log 8a2397b..` shows them one at a time. The rewritten routines have unit and brute-force tests (`tests/run_unit.sh`) that compare them with stock's own logic.

## Repository map

| Path | What it is |
| :- | :- |
| `src/` | fastp source, with the changes |
| `vendor/libdeflate/` | libdeflate 1.26 plus the exact-output compressor changes |
| `scripts/build-3x.sh` | build script |
| `scripts/verify.sh` | one-command build, correctness check and timing |
| `submission/check.py` | stock-vs-new correctness comparison |
| `AGENTS.md`, `VERIFY_WITH_AI.md` | instructions and prompts for AI assistants |
| `tests/` | unit and brute-force tests for the rewritten routines |
| `evidence/` | timing and report-comparison data behind RESULTS.md |
| `docs/PAPER.md` | the project write-up |
| `RESEARCH_HISTORY.md` | how the work unfolded |

## License

MIT, like fastp ([LICENSE](LICENSE)). The bundled libdeflate keeps its own license ([vendor/libdeflate/COPYING](vendor/libdeflate/COPYING)). If you use fastp, please cite the original fastp papers; see [UPSTREAM_README.md](UPSTREAM_README.md).

# Instructions for AI assistants

This file is for AI coding assistants (Claude Code, Codex, Cursor and similar) helping someone build or
check this repository. People can start with [VERIFY_WITH_AI.md](VERIFY_WITH_AI.md), which has prompts to
paste.

## What this repository claims

fastp-3x is fastp v1.3.7 with changes that make it faster without changing what it produces. The claim
being checked:

- **Speed:** at least 3× faster than unchanged fastp v1.3.7, end to end, on **uncompressed** FASTQ input and
  output, with `-w 1` (one worker thread), on Apple Silicon.
- **Correctness:** every output file is byte-identical to unchanged fastp's, and every report value matches.
  Only the HTML report's timestamp and command line may differ. This was verified with default processing
  and `-w 1`; other options and thread counts are outside the claim (with several threads, unmodified fastp's
  own duplication rate varies between runs).

Faster gzip output (`-z 4`) is also byte-identical, but it is a secondary result and below 3× on most
datasets. Don't present gzip results as the main claim.

## The one command

```sh
zsh scripts/verify.sh reads_R1.fastq reads_R2.fastq     # paired-end
zsh scripts/verify.sh reads.fastq                       # single-end
```

It checks the Homebrew prerequisites, builds both programs (this repository and unchanged v1.3.7 from
commit `8a2397b`, which is upstream's `v1.3.7` tag), compares every output file and report value with
`scripts/check.py`, then times alternating stock/new runs and prints the median speedup. Results go to
`.verify/run-*/summary.json`. Useful options: `--runs N` (default 3 pairs), `--gzip`, and `--candidate PATH` to check an
already-installed copy, such as Homebrew's `fastp-3x` (`--candidate "$(which fastp-3x)"`).

If prerequisites are missing it prints the `brew install` command to run. The builds take a few minutes
the first time and are reused after that.

## Test data

Use the person's own FASTQ files if they have them. Otherwise these public datasets were used in
development. They come gzipped from the European Nucleotide Archive, so decompress them first
(`gunzip -k file.fastq.gz`), because the claim is for uncompressed input. Check the MD5 after download.

| Name | Accession | Reads | Files (https://ftp.sra.ebi.ac.uk/vol1/fastq/…) | MD5 |
| :- | :- | :- | :- | :- |
| S3 | DRR090730 | MiSeq genome, paired, up to 301 bp, 1.8M pairs | `DRR090/DRR090730/DRR090730_1.fastq.gz`, `…_2.fastq.gz` | `320b769356b1f263e14a7a1bf89bbf2a`, `90ff182c5c9f59d0585ec8fd3d0e6e50` |
| S2 | DRR354678 | DNBSEQ genome, paired, 200 bp, 2.6M pairs | `DRR354/DRR354678/DRR354678_1.fastq.gz`, `…_2.fastq.gz` | `444846940c4cda2c174ed90e9f281412`, `0193a5a5da95fd9008fd418b680f0a77` |
| S7 | DRR336835 | Ion Torrent amplicon, single-end, 6.2M reads | `DRR336/DRR336835/DRR336835.fastq.gz` | `34bf14a29260923673e462add235be5c` |
| PE150 | ERR8052157 | NovaSeq RNA, paired, 150 bp, 22.6M pairs (large) | `ERR805/007/ERR8052157/ERR8052157_1.fastq.gz`, `…_2.fastq.gz` | `4511428e161c1b8d85caceed297d8533`, `bab966df870ba3531783238dbc641624` |

S3 is the best quick test: each run takes under 20 seconds, so the whole check takes a few minutes, and its
speedup (3.36× on one core) is below the median of the 17 datasets measured.

## How to report results

- Report what the script printed: whether outputs are identical, the wall-clock and CPU-time speedups, the
  number of pairs, and the machine. Don't round a result up or leave out a run.
- If anything says FAIL, show `.verify/run-*/comparison/comparison.json` and stop. Don't change source
  code, compiler flags or fastp options to make it pass.
- Timing is sensitive to other activity. For a fair run, plug in the laptop, turn off Low Power Mode, and
  close heavy apps. If the pairs vary a lot, rerun with `--runs 5` and report all runs, not the best one.
- One core: `-w 1` is fastp's single-worker setting, but both programs still use separate reader and
  writer threads, and macOS cannot pin a process to one core. The **CPU-time** line is the total work
  across all threads, so it shows what a single core would have to do. For a strictly one-core
  wall-clock test, run both programs in an ARM64 Linux container started with `--cpuset-cpus=0`; that is
  how the numbers in RESULTS.md were measured.
- Expect some difference from RESULTS.md on other machines: those numbers come from one M2 Pro Mac. A
  slower disk lowers the ratio a little, because reading and writing files takes the same time for both
  programs.

## Understanding the changes

- `git log --oneline 8a2397b..HEAD` lists the changes one commit at a time; `git diff 8a2397b -- src`
  shows all source changes.
- [docs/PAPER.md](docs/PAPER.md) explains each idea in plain language. [RESULTS.md](RESULTS.md) has the
  measurements.
- `zsh tests/run_unit.sh` runs the unit and brute-force tests that compare each rewritten routine with
  stock's logic.

## Don't

- Don't edit `src/`, `vendor/` or the build flags while verifying. Verification is of this commit as is.
- Don't compare against a different stock version or a Homebrew `fastp`; use the v1.3.7 build the script
  makes.
- Don't commit `.verify/` (it is in `.gitignore`).

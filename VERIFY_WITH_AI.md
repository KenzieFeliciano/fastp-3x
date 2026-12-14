# Verify it with an AI assistant

If you use an AI coding assistant that can run commands on your Mac (Claude Code, Codex or similar), paste
one of these prompts into it. The repository's [AGENTS.md](AGENTS.md) gives the assistant the details: how
to build, which data to use, and how to report results honestly. To do it by hand instead, see
[Comparing step by step](README.md#comparing-step-by-step).

Everything runs locally. The first run builds both programs, which takes a few minutes. You need about
10 GB of free disk space for the S3 test.

## 1. Set up and check the main claim

> Clone https://github.com/KenzieFeliciano/fastp-3x and read its AGENTS.md. Then check the main claim on
> the S3 test dataset (DRR090730): download both files from the European Nucleotide Archive, check their
> MD5s against the table in AGENTS.md, decompress them, and run `zsh scripts/verify.sh` on them. If
> Homebrew packages are missing, tell me the install command before running it. When it finishes, tell
> me whether every output was identical, the wall-clock and CPU-time speedups, and my machine's chip.

## 2. Check it on my own data

> In the fastp-3x repository, run `zsh scripts/verify.sh` on my FASTQ files at PATH_TO_R1 and
> PATH_TO_R2 (or just R1 if single-end). If they are gzipped, decompress copies first. Report whether
> every output was identical and the speedups, exactly as the script printed them.

## 3. Understand what changed

> In the fastp-3x repository, explain what was changed relative to unchanged fastp v1.3.7 (commit
> 8a2397b). Go through `git log 8a2397b..HEAD` one commit at a time, say what each change does and why it
> saves time, and point out anything that could make the output differ from stock's. Then run
> `zsh tests/run_unit.sh` and report the results.

## 4. Review it skeptically

> Act as a skeptical reviewer of the fastp-3x repository. Its claim is in AGENTS.md. Try to find a reason
> it doesn't hold: an output that could differ from fastp v1.3.7's, an unfair timing comparison, a
> dataset-specific shortcut, or work that was skipped. Read the source changes (`git diff 8a2397b -- src
> vendor`), run `zsh scripts/verify.sh` on at least one dataset from AGENTS.md, and list what you checked
> and what you found.

## 5. Strict one-core timing (optional)

> In the fastp-3x repository, run the timing on a single CPU core: build both programs (this repository
> and unchanged fastp v1.3.7 from commit 8a2397b) inside an ARM64 Linux Docker container started with
> `--cpuset-cpus=0`, confirm inside the container that only one core is allowed, then run alternating
> stock/new pairs with `-w 1` on the uncompressed S3 dataset and report the median wall-clock speedup.
> Check that the outputs are identical for every run.

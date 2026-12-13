# Changelog

## 1.3.7-3x.1 (release candidate)

First public release candidate, based on fastp 1.3.7 (`8a2397b`).

- More than 3× faster than fastp 1.3.7 on uncompressed FASTQ with `-w 1` on one Apple Silicon core, on every development dataset measured so far ([RESULTS.md](RESULTS.md)). Output files and reports are byte-identical.
- Faster gzip output (`-z`), byte-identical to fastp's libdeflate 1.26 level-4 output.
- `scripts/verify.sh`: one command to build stock fastp 1.3.7, compare outputs and time both.
- Homebrew formula: `brew install KenzieFeliciano/fastp-3x/fastp-3x` installs the command `fastp-3x`.

Still in progress: the last development datasets, three held-out datasets and an independent audit of the final numbers.

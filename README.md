# fastp one-core research preview

This project speeds up FASTQ preprocessing while preserving the behavior of [OpenGene fastp](https://github.com/OpenGene/fastp). The target is at least **3.00× end-to-end wall-clock speedup on every in-scope real dataset**, with both programs confined to one CPU core on Apple Silicon at `-w 1`. Output gzip must match byte for byte, and report values must agree exactly.

This preview contains development candidate F27 (`b601766471cc93e778649c57e36213b4779e14cc`). Its independently reproduced S1 run measured **3.067× median wall-clock speedup** and **3.081× median process CPU speedup**. The auditor certified the scoped S1 CPU result. The full-suite goal remains open. See [results and evidence](RESULTS.md) and [research history](RESEARCH_HISTORY.md).

## Quick start on Apple Silicon macOS

Install the Xcode Command Line Tools and Homebrew, then build in the source tree. The project's build script compiles its vendored encoder. The original documentation is in [UPSTREAM_README.md](UPSTREAM_README.md).

```sh
brew install pkgconf isa-l highway
zsh scripts/build-3x.sh -j1 INCLUDE_DIRS=vendor/libdeflate
./fastp --version
./fastp -i reads.fastq.gz -o cleaned.fastq.gz -w 1 -z 4 \
  -j report.json -h report.html
```

For paired-end reads, add `-I reads_R2.fastq.gz -O cleaned_R2.fastq.gz`. The `-w 1` setting selects one processing worker. To measure the one-core performance target, constrain the whole program in an ARM64 Linux guest on Apple Silicon with a one-element CPU set.

## Compare against stock

With Python 3 and locally built stock and candidate executables, run this quick correctness check from the repository root. Use a new output directory. For paired input, add `--r2 reads_R2.fastq.gz`.

```sh
python3 submission/check.py --stock /path/to/pinned/fastp \
  --candidate ./fastp --r1 reads.fastq.gz --out comparison
```

Open `comparison/comparison.json` for the result. Both copies of the gzip files, JSON and HTML reports, and command logs are retained. The check validates gzip through EOF, compares compressed SHA-256 and exact JSON values, and compares HTML after removing the invocation and timestamps. It includes the displayed duplication value. This is a correctness check. The measured S1 benchmark used a separate one-core harness.

The reference is unchanged fastp **v1.3.7** at `8a2397b6628ae14127efdb7566f67fc05f9aea56`, built with stock **libdeflate 1.26** at compression level 4. Its upstream libdeflate source tarball SHA-256 is `bba03fffc5538576213675ce6968fcff6ce2e67d82e4d5febea2d05f9f13cf85`. Please confirm this pin against your reference build before comparing outputs or timings.

The source retains the [fastp MIT license](LICENSE) and the [vendored libdeflate license](vendor/libdeflate/COPYING). See upstream fastp for citation information.

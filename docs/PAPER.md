# Making fastp Over 3× Faster on One Core Without Changing a Byte of Its Output

Kenzie Feliciano · December 2026

> Technical write-up for fastp-3x. [RESULTS.md](../RESULTS.md) has the raw timings behind every number.

> **Abstract.** Before scientists can study DNA sequencing data, they have to clean it, and fastp is one of the most popular tools for the job; its original paper has been cited more than 29,000 times [1]. fastp-3x makes it faster without changing what it produces. On one CPU core, it cleans uncompressed FASTQ files 3.80× faster than fastp v1.3.7 (geometric mean over 17 real datasets, 15 of them at 3× or more), and its output files and reports match the original's down to the last byte. Most of the gain comes from doing less work per read: reading text where it sits instead of copying it, counting statistics once instead of twice, and ruling out impossible adapter positions 16 at a time. When the compressed output must match fastp's too, the speedup reaches 3.08× on one dataset and about 2× on the hardest, and Section 5 explains why.

## 1. Background

A single run of a modern DNA sequencer produces hundreds of millions of short DNA fragments called reads. Before anyone can use them to study a disease or piece together a genome, the reads have to be cleaned: low-quality reads are thrown out, and leftover lab chemistry, called adapters, is trimmed off. fastp does this cleaning, and it is one of the most widely used tools in genomics [1, 2]. Labs run it on nearly every dataset, so even a modest speedup saves a lot of computer time.

Reads are stored in FASTQ files. Each read takes four lines of text: a name, the DNA letters (A, C, G and T), a separator line, and a quality score for every letter. fastp goes through the file one read at a time and writes a cleaned copy, along with a report of statistics about the data.

## 2. Goal

> **Make fastp at least 3× faster on uncompressed FASTQ, using only one CPU core, with every output file and report byte-for-byte identical to fastp v1.3.7.**

Three choices shape this goal. **One core** means the speedup has to come from doing less work, not from spreading the same work across more of the computer. **Byte-identical output** means fastp-3x can replace fastp in an existing pipeline without anything downstream changing, and it rules out shortcuts that would trade accuracy for speed. **Uncompressed FASTQ** is the main target; Section 5 covers what happens when the gzip-compressed output must match fastp's too.

## 3. Method

### 3.1 Keeping the comparison fair

**Same starting point.** fastp-3x is compared against the original fastp v1.3.7, built from its unchanged source code (commit `8a2397b`) with the same compiler and settings.

**Truly one core.** fastp's one-thread setting (`-w 1`) still leaves separate threads for reading and writing files, and macOS would spread those across several cores. So both programs ran inside a Linux container that could use only one core of the same Apple Silicon Mac. Runs directly on macOS served as a cross-check.

**Real, varied data.** The test data is public sequencing data: RNA and whole genomes, single and paired reads, several brands of sequencing machine, and reads from under 40 to over 500 letters long. Three more datasets were held back and run only once, after the final version was locked, so nothing could be tuned to them.

**Every run checked.** The two programs took turns, seven times each, swapping who went first so that background activity affected both equally. After every run, each output file's SHA-256 fingerprint and every number in the report were compared with the original's. A single mismatch would throw out the run.

### 3.2 How the speedup works

fastp does the same handful of steps for every read (Figure 1). The S3 dataset, for example, has about 3.6 million reads averaging 256 letters, and the original program spends about 4.4 millionths of a second on each one. Shaving off even a fraction of each step makes a big difference.

**Figure 1.** What fastp does to every read. In bold: the three steps where most of the speedup came from.

| **1. Read** | **2. Count** | **3. Trim** | 4. Filter | 5. Write |
| :- | :- | :- | :- | :- |
| **Find where the read's four lines start and end** | **Tally letters and quality scores for the report** | **Find and cut off leftover adapter sequence** | Drop reads that are too short or too low-quality | Save the cleaned read to the output file |

**Reading in place.** The original program copies each of a read's four lines into a new spot in memory, and it finds the end of each line by checking one character at a time. fastp-3x leaves the text where it already is and finds the line endings 64 characters at a time, using vector instructions (called NEON) that let Apple's chips process many bytes at once. It's like reading a book where it lies instead of retyping every page into a notebook first.

**Counting once.** The report shows statistics for every position in a read, such as how often each letter appears and how good its quality is, both before and after cleaning. The original program counts everything twice, once before cleaning and again after. Most reads come through cleaning unchanged or lose only a few letters at the end, so fastp-3x works out the "after" numbers from the "before" numbers by subtracting only what was removed. It's like counting the coins in a jar once and then subtracting the ones you took out, instead of emptying the jar and counting again.

**Ruling out adapters quickly.** An adapter is a short, known piece of lab DNA that can end up attached to a read. To find one, fastp slides the adapter along the read and, at each position, counts how many letters disagree, allowing a few mistakes. The original compares one letter at a time at every position. fastp-3x checks 16 positions at once and immediately rules out the ones with too many mismatches in their first 16 letters. Only the few positions that survive get the original, full comparison. The original also repeats one search, the one that allows a single missing or extra letter, up to about 145 times per read with the same answer every time. fastp-3x gets that answer in one pass.

**Smaller changes.** Other changes remove repeated setup work, write runs of unchanged reads to the output in one block, and speed up how fastp works out which adapter a dataset uses. Each change is a separate commit, so it can be examined on its own.

**Why the output stays identical.** Every shortcut skips only work whose answer is already known. Whenever a shortcut is not sure, for example when a position might be an adapter match, it hands the decision to fastp's original code. Each change was checked against the original on 182 hand-built edge cases and on tens of millions of randomly generated test cases with zero differences, on top of the output comparison after every timed run.

## 4. Results

Figure 2 compares each measured speedup with the 3× target, and Table 1 lists the times behind the uncompressed results. All 17 datasets were measured with the seven-pair protocol: 14 used during development and 3 held out, run once after the final version was locked.

**Figure 2.** Speedup over fastp v1.3.7 on one CPU core.

*Uncompressed FASTQ in and out (the goal)*

| Dataset | Speedup |
| :- | -: |
| Geometric mean, all 17 | **3.80×** |
| Highest (S1) | **7.56×** |
| Lowest development dataset (SRR1761705) | **2.99×** |
| Lowest held-out dataset (ERR3280113) | **2.43×** |
| Datasets at 3× or more | **15 of 17** |
| *Target* | *3×* |

*gzip output byte-identical to fastp (going further)*

| Dataset | Speedup |
| :- | -: |
| S1 | **3.08×** |
| PE150 | **2.4×** |
| S2 and S7 | **≈2×** |
| S3, the hardest | **1.9×** |

**Table 1.** Uncompressed FASTQ in and out, one core. Times are median wall-clock seconds.

| Dataset | Data | fastp | fastp-3x | Speedup |
| :- | :- | -: | -: | -: |
| S1 (DRR030722) | HiSeq 2500 RNA, single-end, 36 bases | 100.45 | 13.28 | **7.56×** |
| S7 (DRR336835) | Ion Torrent amplicon, single-end, 25–584 bases | 39.57 | 7.66 | **5.16×** |
| Amplicon (ERR10020246) | MiSeq 16S amplicon, paired | 7.47 | 1.56 | **4.80×** |
| S8 (DRR241293) | MiSeq amplicon, paired, 297–301 bases | 40.16 | 10.16 | **3.95×** |
| PE150 (ERR8052157) | NovaSeq RNA, paired, 150 bases | 117.84 | 30.59 | **3.85×** |
| S6 (DRR066491) | HiSeq 2500 genome, paired, 250 bases | 46.50 | 12.18 | **3.82×** |
| ERR10000866 | NextSeq 500 fish genome, paired, 150 bases | 108.68 | 30.18 | **3.60×** |
| S2 (DRR354678) | DNBSEQ-G400 genome, paired, 200 bases | 18.44 | 5.21 | **3.54×** |
| S5 (ERR10019298) | NextSeq 2000 amplicon, paired, 45–100 bases | 35.08 | 10.14 | **3.46×** |
| S4 (DRR540229) | NovaSeq X RNA, paired, 101 bases | 93.23 | 27.39 | **3.40×** |
| S3 (DRR090730) | MiSeq genome, paired, up to 301 bases | 15.85 | 4.72 | **3.36×** |
| DRR013828 | HiSeq 2000 silkworm RNA, paired, 101 bases | 76.21 | 23.38 | **3.26×** |
| ERR10015301 | HiSeq 2500 human RNA, paired, 75 bases | 51.75 | 16.37 | **3.16×** |
| SRR1761705 | HiSeq 2500 gut metagenome, paired, variable length | 69.76 | 23.31 | **2.99×** |
| *Held out:* DRR053214 | MiSeq marine metagenome, paired, variable length | 3.13 | 0.68 | **4.59×** |
| *Held out:* DRR002017 | Genome Analyzer IIx *E. coli* genome, paired, 100 bases | 9.82 | 2.56 | **3.84×** |
| *Held out:* ERR3280113 | NextSeq 550 rabbit RNA, paired, variable length | 24.96 | 10.29 | **2.43×** |
| *Target* | | | | *3×* |

Every output file and report matched the original on every run. Two datasets came in under 3×. SRR1761705 reached 2.99×; its CPU-time speedup was 3.27×, and in the one-core setup fastp-3x waited about 2 seconds per run for file writes. ERR3280113, one of the held-out datasets, reached 2.43×, with a CPU-time speedup of 2.55×, so on that dataset fastp-3x saves less work rather than losing time to noise. Its cause hasn't been investigated; because the dataset was held out, nothing was tuned for it. As a cross-check, native macOS runs with `-w 1` were 3.9× or more by wall clock and 3.2× or more by CPU time on every dataset.

### 4.1 What the speedup is made of

Figure 3 splits an S3 run into two parts. One part is the operating system moving data between the disk and memory. It took about 2 seconds for both programs, because both read and write the same files. The other part is the program's own work, and that is where the difference is: about 14 seconds for the original and 2.3 seconds for fastp-3x, roughly six times less.

**Figure 3.** Where the time goes on S3 (medians of seven runs each).

| | Program's own work | Operating system reading and writing files | Total |
| :- | -: | -: | -: |
| fastp 1.3.7 | about 14 s | about 2 s | **15.9 s** |
| fastp-3x | 2.3 s | about 2.4 s | **4.7 s** |

In everyday terms, at the typical speedup a cleaning job that takes an hour with the original takes about 16 minutes with fastp-3x, and the result is the same file.

### 4.2 Compressed output

When the compressed (gzip) output also had to match fastp's byte for byte, S1 reached 3.08× over seven independently reproduced pairs, PE150 2.4×, S2 and S7 about 2×, and S3 1.9× (Figure 2). Not every dataset reached 3×.

## 5. Why compressed output stops near 2×

Many labs store their reads compressed with gzip, so it is natural to ask for 3× on *compressed* output too. If the compressed bytes themselves must match fastp's, the problem gets much harder. gzip shrinks a file by replacing repeated text with short notes like "copy 12 letters from 300 letters back" [4]. The same file can be compressed with many different sets of notes, and all of them unpack to the same reads. So to produce fastp's exact bytes, fastp-3x's compressor has to pick the same note fastp would at every single position. fastp's compressor, libdeflate at level 4 [3], decides by checking up to 16 earlier spots filed under the same four-letter key, keeping the longest match and breaking ties in favor of the most recent. fastp-3x's compressor makes each of those decisions faster, but it cannot skip any of them.

S3 is the hardest for compressed output because its reads are long, so most of its time goes to compression rather than to per-read work. Once everything else was fast, compression took about 80% of fastp-3x's time. Amdahl's law [5] says the part you can't speed up limits the whole: if compression can only go so fast, so can the program. About twenty complete alternative compressor designs were built and timed, including ones that use NEON to check several candidates at once. All produced identical output, but none reached 3× on every real dataset.

A cost model of the best design, built from measured timings of each step, predicts about 2.85× on S3 even if keeping its lookup table up to date cost nothing. That doesn't prove 3× is impossible, but nothing tried came close. Going further would likely take relaxing one of the constraints: a different compression format, a different compression level, compressed output that unpacks to the same reads without matching byte for byte, or different hardware.

## 6. Limitations

- Two of the 17 datasets came in under 3×: SRR1761705 at 2.99× and the held-out ERR3280113 at 2.43×.
- All speedups were measured with uncompressed input and output, as the goal specifies. Workflows that read or write `.gz` files spend more of their time on compression, so their speedup will be lower.
- All timings come from one Apple Silicon Mac (M2 Pro), so other machines may see different speedups, although the output would be the same.
- Byte-identical output was verified with fastp's default processing and `-w 1`. fastp-3x accepts every fastp option, but other options and thread counts haven't been tested exhaustively.
- The fast paths use ARM NEON instructions. Intel/AMD (x86-64) builds are untested.

## 7. Conclusion

On one Apple Silicon core, fastp-3x is 3.80× faster than fastp v1.3.7 on uncompressed FASTQ (geometric mean over 17 real datasets), at 3× or more on 15 of them, and its output and reports are identical on every one. With identical compressed output it reaches 3× on one dataset, and for the hardest one the measurements show why it stops near 2×.

## References

[1] Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34(17):i884–i890, 2018.

[2] Chen S. fastp 1.0: an ultra-fast all-round tool for FASTQ data quality control and preprocessing. *iMeta*, 2025. doi:10.1002/imt2.70078.

[3] Biggers E. libdeflate, version 1.26. [github.com/ebiggers/libdeflate](https://github.com/ebiggers/libdeflate).

[4] Deutsch P. DEFLATE Compressed Data Format Specification version 1.3. RFC 1951, 1996.

[5] Amdahl GM. Validity of the single processor approach to achieving large scale computing capabilities. AFIPS Spring Joint Computer Conference, 1967.

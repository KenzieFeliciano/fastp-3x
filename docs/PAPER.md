# Making Fastp Over 3× Faster On One Core Without Changing a Byte of its Output

Kenzie Feliciano · CSCI 270 Real-World Problems · December 2026

> Plain-text copy of the project paper (December 2026).

| ≥3.36× | 0 | 27 |
| :-: | :-: | :-: |
| speedup on every dataset measured so far, uncompressed FASTQ on one CPU core | bytes different in any output file or report, checked on every run | program versions, with about 100 ideas tested and ruled out |

**Abstract.** fastp is one of the most widely used tools for preprocessing sequencing data; its original paper has been cited more than 29,000 times [1]. My task this semester was to speed it up. On one CPU core, my version processes uncompressed FASTQ at least 3.36× faster than fastp v1.3.7 on every dataset measured so far, and every output file and report is byte-for-byte identical to the original's. When the gzip output must also match fastp's compressed bytes, it reaches 3.08× on one dataset and about 2× on the hardest. Section 5 goes into why this is the limit. The code and build instructions can be found here: [link].

**Table 1.** Fun facts of the project throughout the semester

| | | | |
| :- | :- | :- | :- |
| **AI sessions** | 179 Codex; 15 Claude, which started 33 sub-agents | **AI tokens** | about 10.7 billion processed; about 44 million written |
| **Cost** | about $500 in Codex credits | **Program versions** | 27 |
| **Ideas ruled out** | about 100 with roughly 20 built as complete exact compressors | **Result summaries** | nearly 300 |
| **Lab notes** | about 140,000 words; about 116 GB of data and results | **Independent reviews** | 67 logged entries |

## 1. The goal

> **Make fastp at least 3× faster on uncompressed FASTQ, using only one CPU core, with every output file and report byte-for-byte identical to fastp v1.3.7.**

This goal was built from what Professor Zhang and I communicated online:

| 3× on uncompressed FASTQ | Identical output | One CPU core |
| :- | :- | :- |
| **October 1 email:** *"I have set the performance improvement target at 3x for uncompressed fastq."* | **Piazza @155, November 10:** *"Your compressed output should also be identical to one outputted by fastp because it is a standard format and many downstream applications use that compressed file directly."* | **Piazza @197, November 25:** *"I could test on Apple, and I will use a single thread."* Asked whether that meant the whole program: *"Entire program uses only one CPU core."* |

For additional context, on October 1, AI gave two high-reaching goals: 1.7× compressed and 2.5× uncompressed. Professor and I then set the target for the uncompressed case.

## 2. How the research was done

I directed a team of AI agents from two systems, OpenAI's Codex and Anthropic's Claude, each with a written role (Figure 1). They coordinated through a shared board, ran heavy jobs one at a time so builds never distorted the timings, and recorded every result in an append-only log.

**Figure 1.** The research team. Only the independent auditor could certify a result.

| | | | |
| :- | :- | :- | :- |
| **Me**: set the rules, scope, priorities, and steering. | **Lead engineer**: wrote, tested and measured the code | **Independent auditor**: the only role allowed to certify a result | **Strategist**: modeled where the time went and chose the next experiment |
| **Router**: escalated hard problems to a stronger model | **Two skeptical graders**: stress-tested plans before they ran | **Prior-art researcher**: searched published methods and code | **Original auditor**: replaced in November by a stricter one |

I wrote the rules the agents worked under and made the scope decisions. We aimed to replicate techniques from established research labs. For example, the auditor rejected results that were premature, unequally measured or not exactly matched, including some of my own. Claude and ChatGPT have their own strengths, I found that Claude was very efficient at general orchestration and planning, while ChatGPT was stronger with technical runs and testing. I attempted long uninterrupted runs (10+ hrs), but found that analyzing AI's processing and steering in real-time led to the best results.

## 3. How I kept the comparison to original fastp fair

| | |
| :- | :- |
| **Same baseline.** fastp v1.3.7 from unchanged source (commit 8a2397b, libdeflate 1.26), built with the same compiler and flags as my version. | **Truly one core.** fastp's `-w 1` setting limits only its worker threads; it still runs separate reader and writer threads, which macOS spreads across cores. Both programs therefore run in a Linux container restricted to one core of the same Apple Silicon Mac. Native macOS runs are a cross-check. |
| **Real, varied data.** Public sequencing runs spanning RNA and whole-genome data, single- and paired-end reads, and read lengths of 36–301 bases. Three held-out datasets stay unrun until the final version is frozen, so nothing is tuned to them. | **Every run checked.** The programs alternate over seven pairs, and the order flips each pair so background load affects both equally. After every run, output files are compared by SHA-256 hash and reports field by field. One mismatch invalidates the run. |

## 4. Results

Figure 2 compares each measured speedup with the 3× target and with the AI estimate from the October 1 email; Table 2 gives the times behind the uncompressed results.

**Figure 2.** Speedup over fastp v1.3.7 on one CPU core. In the doc, a dashed line marks the 3× target and grey bars mark the AI estimate's "excellent outcome" from the October 1 email.

| Uncompressed FASTQ in and out (the goal) | Speedup |
| :- | -: |
| S3, the hardest | **3.36×** |
| PE150 (2 pairs so far) | **3.4–3.5×** |
| *AI estimate* | *2.5×* |

| gzip output byte-identical to fastp (going further) | Speedup |
| :- | -: |
| S1 | **3.08×** |
| PE150 | **2.4×** |
| S2 and S7 | **≈2×** |
| S3, the hardest | **1.9×** |
| *AI estimate* | *1.7×* |

**Table 2.** Uncompressed FASTQ in and out, one core. Times are median wall-clock seconds.

| Dataset | Data | fastp | Mine | Speedup |
| :- | :- | -: | -: | -: |
| S3 (DRR090730), the hardest | MiSeq genome, paired, up to 301 bases | 15.85 | 4.72 | **3.36×** |
| PE150 (ERR8052157) | NovaSeq RNA, paired, 150 bases | 124.1–127.0 | 36.4 | **3.4–3.5×** |
| Twelve more development datasets | seven-pair protocol running now | | | pending |
| Three held-out datasets | run once, after the final version is frozen | | | pending |
| *Target, October 1 email* | | | | *3×* |
| *AI estimate's "excellent outcome"* | | | | *2.5×* |

S3 comes from the full seven-pair protocol; PE150 so far from two pairs. Every remaining dataset is running under the same protocol, and every result will be reported, including any below 3×. As a cross-check, native macOS CPU-time speedups were 4.50× on S3 and 5.2× on PE150.

The gains come mainly from three rebuilt parts: a FASTQ parser that copies less, quality statistics gathered in one pass instead of several, and cheaper adapter and paired-read overlap searches. The program was checked against the original on 182 hand-built edge cases, and the rewritten gzip compressor on thousands of random and targeted inputs. Both matched byte for byte every time.

## 5. Beyond Professor's Assignment: identical compressed output

Most labs store reads gzip-compressed, so I also pursued 3× with compressed output under the strictest reading of the rule: the compressed bytes themselves must match fastp's.

While I did not achieve 3x for all datasets, every dataset beats the initial AI estimate of 1.7× (Figure 2). S1 reached 3.08× over seven independently reproduced pairs; PE150 reached 2.4×, S2 and S7 about 2×, and S3 1.9×.

gzip shrinks a file by replacing repeated text with back-references such as "copy 12 bytes from 300 bytes back" [4]. Many different back-references decode to the same reads, so matching fastp's bytes means making fastp's exact choice at every position. Its compressor, libdeflate at level 4 [3], chooses with a greedy hash-chain search: at each position it checks up to 16 earlier positions whose next four bytes share a hash bucket, keeps the longest match, and breaks ties toward the most recent. My compressor reaches each decision faster, but it cannot skip any.

S3 is hardest because its reads are long. Per-read work is a small share of its cost, and once everything else was sped up, compression was about 80% of my program's time. By Amdahl's law [5], that share caps the overall speedup. About twenty complete alternative compressor designs were built and timed in December, alongside NEON vector instructions that check several candidates at once and ranked or timestamped indexes. All produced identical output, but none could reach 3x on every real dataset.

A cost model of the best design, which was built from measured stage costs, projects about 2.85× on S3 even if maintaining its index were free. That is not a proof that 3× is impossible, but no design we found comes close. It is also consistent with the October 1 estimate: going further "likely requires changing compression format, compression level, output guarantees, or supported hardware".

## 6. How the work started

My proposal targeted adapter matching, which the 2025 fastp paper [2] describes as costly, but profiling showed adapter and overlap checks took under 4% of the running time; parsing, statistics and compression dominated. The first month went into making the measurements trustworthy: pinned versions, alternating repeated runs and exactness checks on every output. That work revealed that unmodified fastp reports slightly different duplication rates across multi-threaded runs, so its single-thread value became the reference.

With 12 threads (before I confined the speedup to one-core), the project reached 2.97×, 2.80× and 1.85× on three datasets, partly through a custom compressor whose smaller but different files were dropped once output had to be identical. Under the one-core rule, moving work to other threads no longer counted, so every gain had to come from doing less work…. Back to the drawing board!

## 7. Conclusion

On one Apple Silicon core, with output and reports byte-for-byte identical to fastp v1.3.7, my version is at least 3.36× faster on uncompressed FASTQ on every dataset measured so far, meeting the 3× target.

With identical compressed output it reaches 3× on one dataset, and on the hardest we measured why it stops near 2×. Every run, failure and rejected idea is preserved in the project logs.

## References

[1] Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34(17):i884–i890, 2018.

[2] Chen S. fastp 1.0: an ultra-fast all-round tool for FASTQ data quality control and preprocessing. *iMeta*, 2025. doi:10.1002/imt2.70078.

[3] Biggers E. libdeflate, version 1.26. github.com/ebiggers/libdeflate.

[4] Deutsch P. DEFLATE Compressed Data Format Specification version 1.3. RFC 1951, 1996.

[5] Amdahl GM. Validity of the single processor approach to achieving large scale computing capabilities. AFIPS Spring Joint Computer Conference, 1967.

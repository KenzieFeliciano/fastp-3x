# Making fastp Over 3× Faster on One Core Without Changing a Byte of Its Output

Kenzie Feliciano · CSCI 270 Real-World Problems · December 2026

> Course paper, draft of December 2026. Its results are preliminary while the final measurements finish; [RESULTS.md](../RESULTS.md) has the latest numbers.

> **Abstract.** Before scientists can study DNA sequencing data, they have to clean it, and fastp is one of the most popular tools for the job. Its original paper has been cited more than 29,000 times [1]. My task this semester was to make it faster without changing what it produces. On one CPU core, my version cleans uncompressed FASTQ files at least 3.36× faster than fastp v1.3.7 on every dataset measured so far, and its output files and reports match the original's down to the last byte. Most of the gain comes from doing less work per read: reading text where it sits instead of copying it, counting statistics once instead of twice, and ruling out impossible adapter positions 16 at a time. When the compressed output must match fastp's too, the speedup reaches 3.08× on one dataset and about 2× on the hardest, and Section 4 explains why. The code is at [github.com/KenzieFeliciano/fastp-3x](https://github.com/KenzieFeliciano/fastp-3x).

**Table 1.** Facts on the project throughout the semester

| | | | |
| :- | :- | :- | :- |
| **AI sessions** | 179 Codex; 15 Claude, which started 33 sub-agents | **AI tokens** | about 10.7 billion processed; about 44 million written |
| **Cost** | about $500 in Codex credits | **Program versions** | 27 |
| **Ideas ruled out** | about 100, with roughly 20 built as complete exact compressors | **Result summaries** | nearly 300 |
| **Lab notes** | about 140,000 words; about 116 GB of data and results | **Independent reviews** | 67 logged entries |

## 1. Introduction

A single run of a modern DNA sequencer produces hundreds of millions of short DNA fragments called reads. Before anyone can use them to study a disease or piece together a genome, the reads have to be cleaned: low-quality reads are thrown out, and leftover lab chemistry, called adapters, is trimmed off. fastp does this cleaning, and it is one of the most widely used tools in genomics [1, 2]. Labs run it on nearly every dataset, so even a modest speedup saves a lot of computer time.

Reads are stored in FASTQ files. Each read takes four lines of text: a name, the DNA letters (A, C, G and T), a separator line, and a quality score for every letter. fastp goes through the file one read at a time and writes a cleaned copy, along with a report of statistics about the data.

At the start of the semester, Professor Zhang set my target, then we clarified some rules on Piazza:

> *“I have set the performance improvement target at 3x for uncompressed fastq.”* — October 1 email
>
> *“Your compressed output should also be identical to one outputted by fastp because it is a standard format and many downstream applications use that compressed file directly.”* — Piazza @155, November 10
>
> *“I could test on Apple, and I will use a single thread.”* Asked whether that meant the whole program: *“Entire program uses only one CPU core.”* — Piazza @197, November 25

Together, these became the project's goal:

> **Make fastp at least 3× faster on uncompressed FASTQ, using only one CPU core, with every output file and report byte-for-byte identical to fastp v1.3.7.**

For context, the October 1 email also included an AI estimate that called 2.5× (uncompressed) and 1.7× (compressed) an "excellent outcome." Professor Zhang's 3× target is above that estimate. The rest of this paper covers how I worked (Methods), what I measured (Results), and what it means, including why matching fastp's compressed output turned out to be much harder (Discussion).

## 2. Methods

### 2.1 A research team made of AI agents

I ran the project like a small research lab staffed by AI agents from two companies, OpenAI's Codex and Anthropic's Claude. Each agent had a written job description. A lead engineer wrote, tested and measured the code. A strategist studied where the time went and chose the next experiment. An independent auditor checked every claim and was the only one allowed to certify a result, and in November I replaced the original auditor with a stricter one. Other agents searched published methods, escalated hard problems to a stronger model, and stress-tested plans before they ran. The agents shared a task board, took turns running heavy jobs so that one job never slowed down another's timing, and recorded every result in a log that could only be added to.

I wrote the rules the agents worked under and made the scope decisions. We copied practices from established research labs. For example, the auditor rejected results that were premature, unfairly measured or not an exact match, including some of my own. Claude and Codex each had their own strengths. Claude was very efficient at orchestration and planning, while Codex was stronger at running and testing the technical work. I tried leaving the agents on long uninterrupted runs (10+ hours), but I got the best results by watching their reasoning and steering them in real time.

### 2.2 Keeping the comparison fair

**Same starting point.** I compared against the original fastp v1.3.7, built from its unchanged source code (commit `8a2397b`) with the same compiler and settings as my version.

**Truly one core.** fastp's one-thread setting (`-w 1`) still leaves separate threads for reading and writing files, and macOS would spread those across several cores. So both programs ran inside a Linux container that could use only one core of the same Apple Silicon Mac. Runs directly on macOS served as a cross-check.

**Real, varied data.** I used public sequencing data: RNA and whole genomes, single and paired reads, several brands of sequencing machine, and reads from 36 to 301 letters long. Three more datasets are held back and run only after the final version is locked, so nothing could inadvertently be tuned to them.

**Every run checked.** The two programs took turns, seven times each, swapping who went first so that background activity affected both equally. After every run, each output file's SHA-256 fingerprint and every number in the report were compared with the original's. A single mismatch would throw out the run.

### 2.3 How the speedup works

fastp does the same handful of steps for every read (Figure 1). The S3 dataset, for example, has about 3.6 million reads averaging 256 letters, and the original program spends about 4.4 millionths of a second on each one. Shaving off even a fraction of each step makes a big difference.

**Figure 1.** What fastp does to every read. In bold: the three steps where most of my speedup came from.

| **1. Read** | **2. Count** | **3. Trim** | 4. Filter | 5. Write |
| :- | :- | :- | :- | :- |
| **Find where the read's four lines start and end** | **Tally letters and quality scores for the report** | **Find and cut off leftover adapter sequence** | Drop reads that are too short or too low-quality | Save the cleaned read to the output file |

**Reading in place.** The original program copies each of a read's four lines into a new spot in memory, and it finds the end of each line by checking one character at a time. My version leaves the text where it already is and finds the line endings 64 characters at a time, using vector instructions (called NEON) that let Apple's chips process many bytes at once. It's like reading a book where it lies instead of retyping every page into a notebook first.

**Counting once.** The report shows statistics for every position in a read, such as how often each letter appears and how good its quality is, both before and after cleaning. The original program counts everything twice, once before cleaning and again after. Most reads come through cleaning unchanged or lose only a few letters at the end, so my version works out the "after" numbers from the "before" numbers by subtracting only what was removed. It's like counting the coins in a jar once and then subtracting the ones you took out, instead of emptying the jar and counting again.

**Ruling out adapters quickly.** An adapter is a short, known piece of lab DNA that can end up attached to a read. To find one, fastp slides the adapter along the read and, at each position, counts how many letters disagree, allowing a few mistakes. The original compares one letter at a time at every position. My version checks 16 positions at once and immediately rules out the ones with too many mismatches in their first 16 letters. Only the few positions that survive get the original, full comparison. The original also repeats one search, the one that allows a single missing or extra letter, up to about 145 times per read with the same answer every time. My version gets that answer in one pass.

**Smaller changes.** Other changes remove repeated setup work, write runs of unchanged reads to the output in one block, and speed up how fastp works out which adapter a dataset uses. Each change is a separate step in the project's history, so it can be examined on its own.

**Why the output stays identical.** Every shortcut skips only work whose answer is already known. Whenever a shortcut is not sure, for example when a position might be an adapter match, it hands the decision to fastp's original code. Each change was checked against the original on 182 hand-built edge cases and on tens of millions of randomly generated test cases with zero differences, on top of the output comparison after every timed run.

## 3. Results

Figure 2 compares each measured speedup with the 3× target and with the AI estimate, and Table 2 lists the times behind the uncompressed results. These results are preliminary: the remaining development datasets are still running, and the three held-out datasets run after the final version is locked.

**Figure 2.** Speedup over fastp v1.3.7 on one CPU core, compared with the 3× target and the AI estimate of an "excellent outcome" from the October 1 email.

*Uncompressed FASTQ in and out (the goal)*

| Dataset | Speedup |
| :- | -: |
| S3, the hardest | **3.36×** |
| PE150 (2 pairs so far) | **3.4–3.5×** |
| *Target* | *3×* |
| *AI estimate* | *2.5×* |

*gzip output byte-identical to fastp (going further)*

| Dataset | Speedup |
| :- | -: |
| S1 | **3.08×** |
| PE150 | **2.4×** |
| S2 and S7 | **≈2×** |
| S3, the hardest | **1.9×** |
| *AI estimate* | *1.7×* |

**Table 2.** The actual goal: uncompressed FASTQ in and out, one core. Times are median wall-clock seconds.

| Dataset | Data | fastp | Mine | Speedup |
| :- | :- | -: | -: | -: |
| S3 (DRR090730), the hardest | MiSeq genome, paired, up to 301 bases | 15.85 | 4.72 | **3.36×** |
| PE150 (ERR8052157) | NovaSeq RNA, paired, 150 bases | 124.1–127.0 | 36.4 | **3.4–3.5×** |
| Twelve more development datasets | seven-pair protocol running now | | | pending |
| Three held-out datasets | run once, after the final version is frozen | | | pending |
| *Goal* | | | | *3×* |
| *AI estimate's "excellent outcome"* | | | | *2.5×* |

S3 comes from the full seven-pair protocol and PE150 so far from two pairs. Every remaining dataset is running under the same protocol, and every result will be reported, including any below 3×. As a cross-check, native macOS CPU-time speedups were 4.50× on S3 and 5.2× on PE150.

### 3.1 What the speedup is made of

Figure 3 splits an S3 run into two parts. One part is the operating system moving data between the disk and memory. It took about 2 seconds for both programs, because both read and write the same files. The other part is the program's own work, and that is where the difference is: about 14 seconds for the original and 2.3 seconds for mine, roughly six times less.

**Figure 3.** Where the time goes on S3 (medians of seven runs each).

| | Program's own work | Operating system reading and writing files | Total |
| :- | -: | -: | -: |
| Original fastp | about 14 s | about 2 s | **15.9 s** |
| My version | 2.3 s | about 2.4 s | **4.7 s** |

In everyday terms, a cleaning job that takes an hour with the original takes about 18 minutes with mine, and the result is the same file.

### 3.2 Compressed output

When the compressed (gzip) output also had to match fastp's byte for byte, S1 reached 3.08× over seven independently reproduced pairs, PE150 2.4×, S2 and S7 about 2×, and S3 1.9× (Figure 2). Every dataset beat the AI estimate of 1.7×, but not every dataset reached 3×.

## 4. Discussion

The uncompressed goal was met on every dataset measured so far, including S3, the dataset that was hardest for every version of the program. The speedup came from doing less work per read, not from using more of the computer, which matters since the rules allowed the use of only one core.

### 4.1 Why compressed output stops near 2×

Out of interest, and because many labs store their reads compressed with gzip, I tried to go beyond the uncompressed output goal and see if I could achieve 3x for *compressed* output. Under the strictest reading of the rule, the compressed bytes themselves must match fastp's. gzip shrinks a file by replacing repeated text with short notes like "copy 12 letters from 300 letters back" [4]. The same file can be compressed with many different sets of notes, and all of them unpack to the same reads. So to produce fastp's exact bytes, my compressor has to pick the same note fastp would at every single position. fastp's compressor, libdeflate at level 4 [3], decides by checking up to 16 earlier spots filed under the same four-letter key, keeping the longest match and breaking ties in favor of the most recent. My compressor makes each of those decisions faster, but it cannot skip any of them.

S3 is the hardest because its reads are long, so most of its time goes to compression rather than to per-read work. Once everything else was fast, compression took about 80% of my program's time. Amdahl's law [5] says the part you can't speed up limits the whole: if compression can only go so fast, so can the program (though I'd like to think that more AI-driven research like this will find ways to speed up that part too). In December, we built and timed about twenty complete alternative compressor designs, including ones that use NEON to check several candidates at once. All produced identical output, but none reached 3× on every real dataset.

A cost model of the best design, built from measured timings of each step, predicts about 2.85× on S3 even if keeping its lookup table up to date cost nothing. That doesn't prove 3× is impossible, but nothing we found came close. It also matches the October 1 estimate, which said going further "likely requires changing compression format, compression level, output guarantees, or supported hardware." Professor Zhang's rules rule out all four since the output has to be gzip, it has to match fastp's level-4 output byte for byte, and it has to run on one Apple Silicon core.

### 4.2 How the approach changed throughout the semester

My proposal targeted adapter matching, which the 2025 fastp paper [2] describes as costly. But when I measured where the time actually went, adapter and overlap checks took under 4% of it, and reading, counting and compression took most of the rest. Adapter search only became worth speeding up later, once the bigger costs had shrunk. The first month went into making the measurements trustworthy: pinned versions, alternating repeated runs and exactness checks on every output. Along the way we found that unmodified fastp reports slightly different duplication rates from one multi-threaded run to the next, so its single-thread value became the reference.

With 12 threads, before the one-core rule, the project reached 2.97×, 2.80× and 1.85× on three datasets, partly by using a custom compressor whose files were smaller but different. We dropped it once the output had to be identical. Under the one-core rule, moving work to other threads no longer counted, so every gain had to come from doing less work. Back to the drawing board!

### 4.3 Limitations

The remaining development datasets and the three held-out datasets were still being measured when this was written, and the independent auditor has not yet reviewed the final numbers. All timings come from one Apple Silicon Mac, so other machines may see different speedups, although the output would be the same.

### 4.4 Conclusion

On one Apple Silicon core, my version of fastp is at least 3.36× faster on uncompressed FASTQ on every dataset measured so far, and its output and reports are identical to fastp v1.3.7's. That meets the 3× target. With identical compressed output it reaches 3× on one dataset, and for the hardest one we measured why it stops near 2×. Every run, failure and rejected idea is saved in the project logs.

## References

[1] Chen S, Zhou Y, Chen Y, Gu J. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics* 34(17):i884–i890, 2018.

[2] Chen S. fastp 1.0: an ultra-fast all-round tool for FASTQ data quality control and preprocessing. *iMeta*, 2025. doi:10.1002/imt2.70078.

[3] Biggers E. libdeflate, version 1.26. [github.com/ebiggers/libdeflate](https://github.com/ebiggers/libdeflate).

[4] Deutsch P. DEFLATE Compressed Data Format Specification version 1.3. RFC 1951, 1996.

[5] Amdahl GM. Validity of the single processor approach to achieving large scale computing capabilities. AFIPS Spring Joint Computer Conference, 1967.

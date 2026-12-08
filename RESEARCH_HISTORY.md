# How the fastp project progressed

The project asks whether fastp can finish at least three times faster on a single Apple Silicon CPU core while producing exactly the same gzip files and report values as fastp v1.3.7. That requirement turns the original encoder into a specification. A different compression decision can change the file even when every cleaned read still matches.

| When | What changed | How it redirected the work |
| --- | --- | --- |
| Early November | The project pinned the stock release and benchmark inputs. It added repeated runs and exact output checks. | Runs became comparable, and changes that altered gzip or report values could be ruled out early. |
| Late November | The protocol moved to one enforced core for the whole program. | Improvements from overlapping reader, worker, and writer threads no longer counted toward the target. Time spent in compression became a priority on the hardest datasets. |
| Early December | Successive candidates sped up adapter search, the single-end read path, and portions of the exact encoder. | The independently reproduced F27 comparison reached 3.067× median wall speed on S1, while harder development datasets remained below target. |
| December 6–8 | Short traces let us reject several proposed encoder shortcuts before running whole datasets. | We learned to count cache traffic and index updates alongside the comparisons a shortcut removes. |

One example illustrates why the project moved to short tests. A wider match-history entry eliminated about 98% of the modeled reads of candidate input bytes on two short S2 traces. It also tripled modeled cache misses. Putting more information next to each link avoided a lookup but made the table much larger, so the team dropped that layout before a native benchmark. A later compact layout avoided roughly 30% of candidate visits' byte comparisons and still fell short of its cache-traffic target. These are results from trace models. [Wider-layout data](evidence/inline-link-traffic.jsonl) · [Compact-layout data](evidence/relative-link-traffic.jsonl)

The current result is a useful demonstration on one real dataset and a measured description of where the overall goal still falls short. The next milestone is one frozen candidate that can survive the same exactness checks and clear 3.00× on every required dataset, including the held-outs. [Benchmark results](RESULTS.md)

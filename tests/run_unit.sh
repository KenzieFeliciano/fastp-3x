#!/bin/zsh
# Unit and brute-force tests against stock's own logic (no data needed). Usage: tests/run_unit.sh
set -euo pipefail
cd "${0:A:h}/.."
B=${TMPDIR:-/tmp}/fastp3x-tests; mkdir -p $B
sed -n '/^static int firstOneGapMatch/,/^}/p' src/adaptertrimmer.cpp > $B/fogm.inc
{ sed -n '/^static inline int ev1MatchAdapter/,/^}/p' src/evaluator.cpp; awk '/^namespace \{$/ && !d {f=1} /^Evaluator::Evaluator/ {if (f) d=1; f=0} f' src/evaluator.cpp; } > $B/seedtest.inc
c++ -std=c++11 -O2 -I src -I $B -include climits -include vector -include algorithm -DFOGM='"fogm.inc"' tests/adaptertest.cpp src/matcher.cpp -o $B/adaptertest 2>/dev/null
c++ -std=c++11 -O2 -I src -I $B tests/seedtest.cpp -o $B/seedtest
c++ -std=c++11 -O2 -pthread -I src tests/d3unit.cpp src/duplicate.cpp -o $B/d3unit
echo "== adapter one-gap search vs stock matcher";   $B/adaptertest 1000000
echo "== seeded adapter detection vs stock scan";   $B/seedtest 100000
echo "== deterministic duplication vs serial oracle"; $B/d3unit 1 | tail -2

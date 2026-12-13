#!/bin/zsh
# One-command check of fastp-3x against unchanged fastp v1.3.7 on your own FASTQ files.
#
#   zsh scripts/verify.sh reads_R1.fastq [reads_R2.fastq]
#   zsh scripts/verify.sh --runs 5 reads_R1.fastq reads_R2.fastq
#   zsh scripts/verify.sh --gzip reads_R1.fastq reads_R2.fastq     # gzip output (-z 4) instead
#   zsh scripts/verify.sh --candidate "$(which fastp-3x)" reads.fastq   # check a Homebrew-installed copy
#
# It builds both programs if needed, compares every output file and report value (scripts/check.py),
# then times alternating stock/new runs with -w 1 and prints the median speedup. Each timed run's
# output fingerprints are checked against the stock run too. Everything is written under .verify/.
set -euo pipefail
REPO=${0:A:h:h}
cd "$REPO"
STOCK_COMMIT=8a2397b6628ae14127efdb7566f67fc05f9aea56       # upstream OpenGene/fastp tag v1.3.7
LIBDEFLATE_COMMIT=92e6a0db9fa848d742f9eb286c92afc60f2c3dda  # upstream ebiggers/libdeflate tag v1.26

runs=3; gzip=0; inputs=(); CAND=
while (( $# )); do
  case $1 in
    --runs) runs=$2; shift 2 ;;
    --gzip) gzip=1; shift ;;
    --candidate) CAND=${2:A}; shift 2 ;;
    -h|--help) sed -n 2,11p "$0"; exit 0 ;;
    -*) print -u2 "unknown option: $1"; exit 2 ;;
    *) inputs+=("${1:A}"); shift ;;
  esac
done
(( ${#inputs} == 1 || ${#inputs} == 2 )) || { print -u2 "usage: zsh scripts/verify.sh [--runs N] [--gzip] [--candidate PATH] R1.fastq [R2.fastq]"; exit 2; }
(( runs >= 1 )) || { print -u2 "--runs must be at least 1"; exit 2; }
for f in $inputs; do
  [[ -f $f ]] || { print -u2 "input not found: $f"; exit 2; }
  if [[ $f == *.gz ]]; then
    print -u2 "The 3x claim is for uncompressed FASTQ input and output. Decompress first, for example:"
    print -u2 "  gunzip -k $f"
    exit 2
  fi
done

say() { print -r -- "==> $*"; }
# FASTP_* variables are development switches; make sure none leak into the builds or the timed runs.
for v in ${(k)parameters[(I)FASTP_*]}; do unset $v; done

# 1. Prerequisites -----------------------------------------------------------------------------------
[[ $(uname -s) == Darwin && $(uname -m) == arm64 ]] || say "warning: built and measured on Apple Silicon macOS; this machine is $(uname -sm)"
command -v brew >/dev/null || { print -u2 "Homebrew is required: see https://brew.sh"; exit 3; }
missing=()
for p in pkgconf isa-l highway; do brew list --versions $p >/dev/null 2>&1 || missing+=($p); done
if (( ${#missing} )); then
  print -u2 "Missing Homebrew packages. Install them, then run this again:"
  print -u2 "  brew install ${missing[*]}"
  exit 3
fi
mkdir -p .verify

# 2. Build fastp-3x (this repository) ---------------------------------------------------------------
if [[ -n $CAND ]]; then
  [[ -x $CAND ]] || { print -u2 "candidate not found: $CAND"; exit 2; }
elif [[ ! -x ./fastp ]]; then
  say "building fastp-3x (a few minutes)"
  zsh scripts/build-3x.sh -j4 INCLUDE_DIRS=vendor/libdeflate > .verify/build-3x.log 2>&1 || { tail -30 .verify/build-3x.log; exit 4; }
fi

# 3. Build unchanged fastp v1.3.7 against unmodified libdeflate 1.26 ----------------------------------
# fastp 1.3.7's gzip output depends on the libdeflate version it links. Homebrew now ships a newer
# libdeflate, so stock is linked statically against the official 1.26 release, as in our measurements.
LD126=.verify/libdeflate-1.26
if [[ ! -f $LD126/build/libdeflate.a ]]; then
  say "fetching and building libdeflate 1.26 for stock fastp"
  rm -rf $LD126
  git clone --quiet --depth 1 --branch v1.26 https://github.com/ebiggers/libdeflate.git $LD126 > .verify/build-libdeflate.log 2>&1
  [[ $(git -C $LD126 rev-parse HEAD) == $LIBDEFLATE_COMMIT ]] || { print -u2 "libdeflate source is not v1.26 ($LIBDEFLATE_COMMIT)"; exit 4; }
  mkdir -p $LD126/build
  for f in lib/adler32.c lib/arm/cpu_features.c lib/crc32.c lib/deflate_compress.c lib/deflate_decompress.c \
           lib/gzip_compress.c lib/gzip_decompress.c lib/utils.c lib/zlib_compress.c lib/zlib_decompress.c; do
    cc -std=c99 -DNDEBUG -O3 -I$LD126 -c $LD126/$f -o $LD126/build/${f:t:r}.o
  done
  ar rcs $LD126/build/libdeflate.a $LD126/build/*.o
fi
STOCK=.verify/stock
if [[ -x $STOCK/fastp ]] && otool -L $STOCK/fastp | grep -q libdeflate; then
  say "rebuilding stock fastp: the existing build links a shared libdeflate"
  rm -f $STOCK/fastp
fi
if [[ ! -x $STOCK/fastp ]]; then
  say "building unchanged fastp v1.3.7 (a few minutes)"
  if [[ ! -d $STOCK ]]; then
    if git cat-file -e $STOCK_COMMIT^{commit} 2>/dev/null; then
      git worktree prune
      git worktree add --detach $STOCK $STOCK_COMMIT > .verify/build-stock.log 2>&1
    else   # no git history (e.g. a zip download): take the official upstream release instead
      git clone --quiet --depth 1 --branch v1.3.7 https://github.com/OpenGene/fastp.git $STOCK > .verify/build-stock.log 2>&1
    fi
  fi
  [[ $(git -C $STOCK rev-parse HEAD) == $STOCK_COMMIT ]] || { print -u2 "stock source is not fastp v1.3.7 ($STOCK_COMMIT)"; exit 4; }
  (cd $STOCK && make clean >/dev/null 2>&1; make -j4 CXX=c++ LIBRARY_DIRS=$REPO/$LD126/build INCLUDE_DIRS=$REPO/$LD126) \
    >> .verify/build-stock.log 2>&1 || { tail -30 .verify/build-stock.log; exit 4; }
  if otool -L $STOCK/fastp | grep -q libdeflate; then print -u2 "stock fastp linked a shared libdeflate instead of 1.26"; exit 4; fi
fi
[[ $(git -C $STOCK rev-parse HEAD) == $STOCK_COMMIT ]] || { print -u2 "$STOCK is not at $STOCK_COMMIT; delete .verify/stock and rerun"; exit 4; }

[[ -n $CAND ]] || CAND=$REPO/fastp
say "fastp-3x: $($CAND --version 2>&1)  sha256 $(shasum -a 256 $CAND | cut -c1-12)  $CAND"
say "stock:    $($STOCK/fastp --version 2>&1)  sha256 $(shasum -a 256 $STOCK/fastp | cut -c1-12)  commit ${STOCK_COMMIT[1,7]}"

# 4. Correctness: every output file and report value --------------------------------------------------
OUT=.verify/run-$(date +%Y%m%d-%H%M%S)
mkdir -p $OUT/timing
args=(--stock $STOCK/fastp --candidate $CAND --r1 ${inputs[1]} --out $OUT/comparison)
(( ${#inputs} == 2 )) && args+=(--r2 ${inputs[2]})
(( gzip )) && args+=(--gzip)
say "comparing every output file and report value"
correct=PASS
python3 scripts/check.py $args || correct=FAIL
expected=$(python3 -c 'import json,sys; d=json.load(open(sys.argv[1])); print(" ".join(v["sha256"] for v in d["stock"]["outputs"].values()))' $OUT/comparison/comparison.json 2>/dev/null || true)

# 5. Timing: alternating pairs, -w 1, median wall clock and median CPU time -----------------------------
ext=fastq; (( gzip )) && ext=fastq.gz
say "timing $runs alternating stock/new pairs with -w 1 (each S3-sized run takes 5-20 s)"
timed_ok=1
for i in {1..$runs}; do
  if (( i % 2 )); then order=(stock new); else order=(new stock); fi
  for arm in $order; do
    bin=$CAND; [[ $arm == stock ]] && bin=$STOCK/fastp
    d=$OUT/timing/$i-$arm; mkdir -p $d
    cmd=($bin -i ${inputs[1]} -o $d/out1.$ext -w 1 -j $d/report.json -h $d/report.html)
    (( ${#inputs} == 2 )) && cmd+=(-I ${inputs[2]} -O $d/out2.$ext)
    (( gzip )) && cmd+=(-z 4)
    /usr/bin/time -p $cmd > /dev/null 2> $d/stderr.txt
    got=$(shasum -a 256 $d/out*.$ext | awk '{print $1}' | tr '\n' ' ' | sed 's/ $//')
    [[ -n $expected && $got == $expected ]] || timed_ok=0
    rm -f $d/out*.$ext
    print -r -- "    pair $i  $arm  $(grep '^real' $d/stderr.txt | awk '{print $2}') s"
  done
done

python3 - $OUT $correct $timed_ok $runs <<'EOF'
import json, platform, re, statistics, subprocess, sys
from pathlib import Path
out, correct, timed_ok, runs = Path(sys.argv[1]), sys.argv[2], sys.argv[3] == "1", int(sys.argv[4])
def t(arm, key):
    vals = []
    for d in sorted((out / "timing").glob(f"*-{arm}")):
        s = dict(re.findall(r"^(real|user|sys) ([\d.]+)$", (d / "stderr.txt").read_text(), re.M))
        vals.append(float(s["real"]) if key == "wall" else float(s["user"]) + float(s["sys"]))
    return statistics.median(vals), vals
sysctl = lambda k: subprocess.run(["sysctl", "-n", k], capture_output=True, text=True).stdout.strip()
r = {}
for key in ("wall", "cpu"):
    (ms, vs), (mn, vn) = t("stock", key), t("new", key)
    r[key] = dict(stock_median=ms, new_median=mn, speedup=ms / mn if mn else float('nan'), stock=vs, new=vn)
summary = dict(outputs_identical=correct, timed_runs_identical=timed_ok, pairs=runs,
               machine=dict(chip=sysctl("machdep.cpu.brand_string"), memory_gb=int(sysctl("hw.memsize") or 0) // 2**30,
                            macos=platform.mac_ver()[0]), **r)
(out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
m = summary["machine"]
print(f"""
================ fastp-3x verification ================
Machine            {m['chip']}, {m['memory_gb']} GB, macOS {m['macos']}
Outputs identical  {correct}   (every output file, every JSON value, HTML report)
Timed runs match   {'PASS' if timed_ok else 'FAIL'}   (output fingerprints of all {2 * runs} timed runs)
Wall clock         stock {r['wall']['stock_median']:.2f} s   new {r['wall']['new_median']:.2f} s   speedup {r['wall']['speedup']:.2f}x
CPU time           stock {r['cpu']['stock_median']:.2f} s   new {r['cpu']['new_median']:.2f} s   speedup {r['cpu']['speedup']:.2f}x
(medians of {runs} alternating pairs; details in {out}/summary.json)
=======================================================""")
sys.exit(0 if correct == "PASS" and timed_ok else 1)
EOF

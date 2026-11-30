#!/bin/zsh
# Build fastp-3x: vendor/libdeflate -> lib/libdeflate.a (frozen library flags, same objects as the project's
# F10/H8b/H8c builds), then fastp with the upstream Makefile. Usage: scripts/build-3x.sh [extra make args]
set -euo pipefail
cd "${0:A:h}/.."
V=vendor/libdeflate
mkdir -p lib obj/libdeflate
for f in lib/adler32.c lib/arm/cpu_features.c lib/crc32.c lib/deflate_compress.c lib/deflate_decompress.c \
         lib/gzip_compress.c lib/gzip_decompress.c lib/utils.c lib/zlib_compress.c lib/zlib_decompress.c; do
  cc -std=c99 -DNDEBUG -O3 -g -I$V -c $V/$f -o obj/libdeflate/${f:t:r}.o
done
rm -f lib/libdeflate.a && ar rcs lib/libdeflate.a obj/libdeflate/*.o
# the upstream Makefile does not list lib/libdeflate.a as a dependency of fastp: force the link
rm -f fastp
make -j8 CXX=c++ LIBRARY_DIRS=lib "$@"
shasum -a 256 lib/libdeflate.a fastp

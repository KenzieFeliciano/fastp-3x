// fastinflate: streaming gzip (RFC 1952) / deflate (RFC 1951) decoder for fastp's reader.
// Table-driven, 64-bit bit buffer, resumable mid-block so output can be produced in fixed-size
// chunks while keeping 32 KiB of history. Multi-member gzip, CRC32 + ISIZE checked per member.
#ifndef FASTINFLATE_H
#define FASTINFLATE_H
#include <stdio.h>
#include <stddef.h>

struct FastInflate;

#define FI_FRONT 32768   // writable bytes required in front of every output buffer

// Decoder reading from `f`. `pre`/`preLen` are bytes already read from the start of the stream
// (consumed before any further fread from f); may be NULL/0.
FastInflate* fi_new(FILE* f, const unsigned char* pre, size_t preLen);
void fi_free(FastInflate* d);

// Decode into out[0..cap). out[-FI_FRONT..-1] must be writable (scratch; history is copied there).
// Returns bytes produced (>= 0). Sets *finished when the last member ended and the input is fully
// consumed (a call may return > 0 bytes and finished together). Errors: -1 format error (message
// via fi_error), -2 truncated input, -3 invalid or truncated header of a member after the first
// (trailing garbage). cap must be >= 4096.
long fi_read(FastInflate* d, unsigned char* out, size_t cap, int* finished);
const char* fi_error(FastInflate* d);
// compressed bytes consumed so far (progress reporting)
size_t fi_in_bytes(FastInflate* d);

#endif

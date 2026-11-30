#ifndef FQGZ_H
#define FQGZ_H
#include <stddef.h>
struct FqGz;
// per-file frozen cost model (1/16-bit units), shared by all encoders of one effort level
struct FqCosts { short litc[256]; short lenc[259]; short distc[30]; };
FqGz* fqgz_new(int fallbackLevel);
void fqgz_free(FqGz* g);
size_t fqgz_bound(size_t n);
// encoder effort: 1 fast, 2 medium, 3 full (default)
void fqgz_set_mode(FqGz* g, int mode);
// derive a cost model from one member (deterministic), export it, and import it as frozen
void fqgz_warm(FqGz* g, const char* in, size_t n);
void fqgz_get_costs(FqGz* g, FqCosts* out);
void fqgz_set_frozen_costs(FqGz* g, const FqCosts* in);
// Returns compressed gzip member size, or 0 if cap < fqgz_bound(n). Input must have at
// least one readable byte past n (std::string::data() provides the terminator).
size_t fqgz_compress(FqGz* g, const char* in, size_t n, char* out, size_t cap);
#endif

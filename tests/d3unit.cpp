// F16 D3 unit test: Duplicate::storePack/endPhase under concurrency vs an independent serial oracle, at integer precision.
// The oracle applies the stock Bloom rule in input order with two std::unordered_set<uint32> (a value is "set" once seen):
// a read/pair is a duplicate iff its h0 was already seen in buffer 0 AND its h1 was already seen in buffer 1.
// Build: c++ -std=c++11 -O2 -pthread -I src d3unit.cpp src/duplicate.cpp -o d3unit
#include <atomic>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <unistd.h>
#include <string>
#include <thread>
#include <unordered_set>
#include <vector>
#include "duplicate.h"

struct Case { const char* name; int W; long n; long after; int maxAhead; bool split; bool dynamic; int delayPack; int delayMs; int jitterPct; int sizes; };

static void oracle(const std::vector<uint32>& h0, const std::vector<uint32>& h1, uint64& total, uint64& dups) {
    std::unordered_set<uint32> s0, s1; s0.reserve(h0.size() * 2); s1.reserve(h1.size() * 2);
    total = 0; dups = 0;
    for (size_t i = 0; i < h0.size(); i++) {
        bool a = !s0.insert(h0[i]).second;   // insert in buffer-0 order, then buffer 1, as applyBloomFilter does
        bool b = !s1.insert(h1[i]).second;
        dups += (a && b); total++;
    }
}

// Liveness regression (Codex 2026-11-26): W=2, switch after 1 stored read, max-ahead 2. Pack 0 (one read) chooses the D2
// format and pauses before publishing; the other worker switches on pack 1, publishes packs 1-3 and must wait for pack 0.
// Pack 0 is then published and its worker reaches the end-phase barrier. Before the fix nobody drained and both waited
// forever. A watchdog turns a hang into a failure.
static int livenessRegression() {
    setenv("FASTP_D3_AFTER", "1", 1); setenv("FASTP_D3_MAX_AHEAD", "2", 1); setenv("FASTP_D3_TEST_PREPUB", "0:800", 1);
    unsetenv("FASTP_D3_TEST_DELAY"); unsetenv("FASTP_DISABLE_D3");
    alignas(Options) static unsigned char ob[sizeof(Options)];
    memset(ob, 0, sizeof ob);
    Options* opt = reinterpret_cast<Options*>(ob);
    opt->duplicate.accuracyLevel = 1; opt->duplicate.dedup = false; opt->thread = 2; opt->split.enabled = false;
    Duplicate* d = new Duplicate(opt, true);
    const int cnt[4] = {1, 1000, 1000, 1000};
    std::vector<uint32> h0, h1; std::mt19937_64 g(7);
    for (int k = 0; k < 4; k++) for (int p = 0; p < cnt[k]; p++) { uint64 x = g(); h0.push_back((uint32)x); h1.push_back((uint32)(x >> 32)); }
    for (int p = 0; p < 300; p++) { h0[1 + p] = h0[0]; h1[1 + p] = h1[0]; }   // duplicates of pack 0's read inside pack 1
    auto mk = [&](int k) { long st = 0; for (int i = 0; i < k; i++) st += cnt[i];
        uint32* h = new uint32[2 * cnt[k] + 1]; for (int p = 0; p < cnt[k]; p++) { h[p] = h0[st + p]; h[cnt[k] + p] = h1[st + p]; } return h; };
    std::atomic<bool> done(false);
    std::thread a([&]() { d->storePack(0, mk(0), cnt[0]); d->endPhase(0, 2); });
    std::thread b([&]() { std::this_thread::sleep_for(std::chrono::milliseconds(100));
        for (int k = 1; k < 4; k++) d->storePack(k, mk(k), cnt[k]); d->endPhase(1, 2); });
    std::thread w([&]() { for (int i = 0; i < 150 && !done.load(); i++) std::this_thread::sleep_for(std::chrono::milliseconds(100));
        if (!done.load()) { printf("LIVENESS regression: FAIL (no progress within 15 s)\n"); fflush(stdout); _exit(3); } });
    a.join(); b.join(); done = true; w.join();
    uint64 ot, od; oracle(h0, h1, ot, od);
    const bool ok = d->totalCount() == ot && d->dupCount() == od;
    printf("LIVENESS regression (W=2, after=1, max-ahead 2, pack 0 paused before publish): total %llu/%llu dups %llu/%llu  %s\n",
           (unsigned long long)d->totalCount(), (unsigned long long)ot, (unsigned long long)d->dupCount(), (unsigned long long)od, ok ? "OK" : "FAIL");
    delete d;
    unsetenv("FASTP_D3_TEST_PREPUB");
    return ok ? 0 : 1;
}

int main(int argc, char** argv) {
    if (livenessRegression() != 0) { printf("FAILURES 1\n"); return 1; }
    if (argc > 2 && !strcmp(argv[2], "liveness-only")) { printf("FAILURES 0\n"); return 0; }
    const int rounds = argc > 1 ? atoi(argv[1]) : 3;
    const long T = 262144;
    std::vector<Case> cases = {
        {"replay-only T-1 w8",        8, T - 1, T, 1024, false, true, -1, 0, 5, 0},
        {"replay-only T w8",          8, T,     T, 1024, false, true, -1, 0, 5, 0},
        {"switch at T+1 w8",          8, T + 1, T, 1024, false, true, -1, 0, 5, 0},
        {"switch at T+1 w1",          1, T + 1, T, 1024, false, true, -1, 0, 0, 0},
        {"stream from start w12",    12, 600000, 0, 1024, false, true, -1, 0, 5, 0},
        {"mixed w3 static",           3, 700000, T, 1024, false, false, -1, 0, 5, 1},
        {"mixed w12 small switch",   12, 700000, 3000, 1024, false, true, -1, 0, 20, 1},
        {"delayed early pack bp",    12, 900000, 3000, 16, false, true, 5, 300, 2, 0},
        {"delayed early pack no-bp", 12, 900000, 3000, 16, true, true, 5, 300, 2, 0},
        {"delay at switch pack",      8, 900000, 50000, 32, false, true, 50, 200, 2, 1},
        {"delay near EOF",            8, 500000, T, 64, false, true, 495, 200, 2, 1},
        {"simultaneous switchers",   12, 400000, 100000, 1024, false, true, -1, 0, 0, 0},
        {"D3 disabled (replay)",     12, 600000, -1, 1024, false, true, -1, 0, 5, 1},
    };
    std::mt19937_64 g(20261126);
    long failures = 0;
    for (int r = 0; r < rounds; r++) {
        for (const Case& c : cases) {
            // input: hashes with deliberate structure
            std::vector<uint32> h0(c.n), h1(c.n);
            const uint32 special[] = {0u, 0xFFFFFFFFu, 1u, 0xFFFFFFFEu};
            for (long i = 0; i < c.n; i++) {
                uint64 x = g(); int kind = (int)(x % 100);
                uint32 a = (uint32)(x >> 8), b = (uint32)(x >> 40) * 2654435761u;
                if (i > 0 && kind < 20) { long j = (long)(g() % i); a = h0[j]; b = h1[j]; }               // both bits repeat
                else if (i > 0 && kind < 30) { long j = (long)(g() % i); a = h0[j]; }                      // h0-only repeat
                else if (i > 0 && kind < 40) { long j = (long)(g() % i); b = h1[j]; }                      // h1-only repeat
                else if (i > 0 && kind < 45) { long j = (long)(g() % i); a = h0[j] ^ 1u; b = h1[j] ^ 2u; } // same byte, other bit
                else if (kind < 48) { a = special[g() % 4]; b = special[g() % 4]; }                       // extremes
                else if (kind < 52) { int s = (int)(g() % c.W); a = (uint32)(((uint64)s << 32) / c.W) + (uint32)(g() % 3) - 1; } // shard edges
                h0[i] = a; h1[i] = b;
            }
            // packs: full 1000, or random sizes 0..1000 (sizes=1), with an empty final pack added when sizes=1
            std::vector<long> start; long pos = 0;
            while (pos < c.n) { long sz = c.sizes ? (long)(g() % 1001) : 1000; if (pos + sz > c.n) sz = c.n - pos; start.push_back(pos); pos += sz; }
            start.push_back(c.n);
            if (c.sizes) start.push_back(c.n);   // empty terminal pack
            const long np = (long)start.size() - 1;
            // environment for this Duplicate
            char buf[64];
            if (c.after < 0) setenv("FASTP_DISABLE_D3", "1", 1); else { unsetenv("FASTP_DISABLE_D3"); snprintf(buf, sizeof buf, "%ld", c.after); setenv("FASTP_D3_AFTER", buf, 1); }
            snprintf(buf, sizeof buf, "%d", c.maxAhead); setenv("FASTP_D3_MAX_AHEAD", buf, 1);
            if (c.delayPack >= 0) { snprintf(buf, sizeof buf, "%d:%d", c.delayPack, c.delayMs); setenv("FASTP_D3_TEST_DELAY", buf, 1); }
            else unsetenv("FASTP_D3_TEST_DELAY");
            alignas(Options) static unsigned char ob[sizeof(Options)];
            memset(ob, 0, sizeof ob);
            Options* opt = reinterpret_cast<Options*>(ob);
            opt->duplicate.accuracyLevel = 1; opt->duplicate.dedup = false; opt->thread = c.W; opt->split.enabled = c.split;
            Duplicate* d = new Duplicate(opt, true);
            if (!d->deterministic()) { printf("deterministic mode not selected\n"); return 2; }
            std::atomic<long> next(0), ready(0);
            const auto t0 = std::chrono::steady_clock::now();
            std::vector<std::thread> th;
            for (int t = 0; t < c.W; t++) th.emplace_back([&, t]() {
                std::mt19937 rg(t * 7919 + r);
                ready++; while (ready.load() < c.W) {}                     // all workers start storing at once
                for (long i = 0;; i++) {
                    long k = c.dynamic ? next.fetch_add(1) : t + (long)c.W * i;   // claim in order, or deal k % W
                    if (k >= np) break;
                    long cnt = start[k + 1] - start[k];
                    uint32* h = new uint32[2 * cnt + 1];
                    for (long p = 0; p < cnt; p++) { h[p] = h0[start[k] + p]; h[cnt + p] = h1[start[k] + p]; }
                    if (c.jitterPct && (int)(rg() % 100) < c.jitterPct) std::this_thread::sleep_for(std::chrono::microseconds(rg() % 2000));
                    d->storePack(k, h, (int)cnt);
                }
                d->endPhase(t, c.W);
            });
            for (auto& x : th) x.join();
            const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            uint64 ot, od; oracle(h0, h1, ot, od);
            const bool ok = d->totalCount() == ot && d->dupCount() == od;
            failures += !ok;
            printf("round %d %-26s W=%-2d n=%-7ld packs=%-4ld total %llu/%llu dups %llu/%llu %6.0f ms  %s\n", r, c.name, c.W, c.n, np,
                   (unsigned long long)d->totalCount(), (unsigned long long)ot, (unsigned long long)d->dupCount(), (unsigned long long)od,
                   ms, ok ? "OK" : "FAIL");
            fflush(stdout);
            delete d;
        }
    }
    printf("FAILURES %ld\n", failures);
    return failures ? 1 : 0;
}

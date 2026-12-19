// CPU detection and the public entry points that forward to the selected kernel table.
// Built with baseline flags, so it is safe to run on any x86-64 CPU.
#include "kernels.h"
#include "pgmath/pgmath.h"

#include <atomic>
#if defined(__x86_64__) || defined(_M_X64)
#include <cpuid.h>

static bool bits_set(unsigned reg, unsigned mask) { return (reg & mask) == mask; }

static pgm_isa detect() {
    unsigned a, b, c, d;
    if (!__get_cpuid(1, &a, &b, &c, &d)) return PGM_SCALAR;
    if (!bits_set(c, bit_FMA | bit_AVX | bit_OSXSAVE | bit_POPCNT)) return PGM_SCALAR;
    unsigned lo, hi;  // XCR0: which registers the operating system saves
    __asm__ volatile("xgetbv" : "=a"(lo), "=d"(hi) : "c"(0));
    if (!bits_set(lo, 0x06) || !__get_cpuid_count(7, 0, &a, &b, &c, &d)) return PGM_SCALAR;
    if (!bits_set(b, bit_AVX2 | bit_BMI | bit_BMI2)) return PGM_SCALAR;
    if (!bits_set(lo, 0xE6)) return PGM_AVX2;
    if (!bits_set(b, bit_AVX512F | bit_AVX512DQ | bit_AVX512BW | bit_AVX512VL)) return PGM_AVX2;
    return bits_set(c, bit_AVX512VPOPCNTDQ) ? PGM_AVX512 : PGM_AVX2;
}
#else
#error "pg-math currently targets x86-64 only"
#endif

static const pgm_table *table_for(pgm_isa isa) {
    return isa == PGM_AVX512 ? &pgm_table_avx512 : isa == PGM_AVX2 ? &pgm_table_avx2 : &pgm_table_scalar;
}
static std::atomic<const pgm_table *> active{nullptr};

extern "C" {
pgm_isa pgm_best_isa(void) {
    static std::atomic<int> best{-1};  // constant-initialized, so C programs need no C++ runtime
    int b = best.load(std::memory_order_relaxed);
    if (b < 0) best.store(b = detect(), std::memory_order_relaxed);
    return (pgm_isa)b;
}
pgm_isa pgm_get_isa(void) {
    const pgm_table *t = pgm_kernels();
    return t == &pgm_table_avx512 ? PGM_AVX512 : t == &pgm_table_avx2 ? PGM_AVX2 : PGM_SCALAR;
}
int pgm_set_isa(pgm_isa isa) {
#ifndef PGM_EMULATE_AVX512
    if (isa > pgm_best_isa()) return PGM_ERR_ARG;
#endif
    if (isa < PGM_SCALAR || isa > PGM_AVX512) return PGM_ERR_ARG;
    active.store(table_for(isa), std::memory_order_relaxed);
    return PGM_OK;
}
const char *pgm_isa_name(pgm_isa isa) {
    return isa == PGM_AVX512 ? "avx512" : isa == PGM_AVX2 ? "avx2" : "scalar";
}
const pgm_table *pgm_kernels(void) {
    const pgm_table *t = active.load(std::memory_order_relaxed);
    if (!t) active.store(t = table_for(pgm_best_isa()), std::memory_order_relaxed);
    return t;
}
#define K(ret, name, params, args) \
    ret pgm_##name params { return pgm_kernels()->name args; }
#include "kernels.def"
#undef K
}

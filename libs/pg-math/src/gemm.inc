/* Blocked matrix multiply for one precision. linalg.c includes this twice, defining T, GEMM, NR, TILE.
 * KC is the same for every instruction set, which keeps the rounding the same. */
static void PACK(size_t rows, size_t cols, const T *x, size_t rs, size_t cs, size_t w, T *out) {
    for (size_t j = 0; j < cols; j += w)
        for (size_t i = 0; i < rows; ++i)
            for (size_t l = 0; l < w; ++l) *out++ = j + l < cols ? x[i * rs + (j + l) * cs] : 0;
}

int GEMM(int transa, int transb, size_t m, size_t n, size_t k, T alpha, const T *a, size_t lda, const T *b, size_t ldb,
         T beta, T *c, size_t ldc) {
    const pgm_table *kt = pgm_kernels();
    const size_t nr = (size_t)kt->NR, ars = transa ? 1 : lda, acs = transa ? lda : 1, brs = transb ? 1 : ldb, bcs = transb ? ldb : 1;
    if (beta != 1)
        for (size_t i = 0; i < m; ++i)
            for (size_t j = 0; j < n; ++j) c[i * ldc + j] = beta == 0 ? 0 : beta * c[i * ldc + j];
    if (m == 0 || n == 0 || k == 0 || alpha == 0) return PGM_OK;
    const size_t kc = k < KC ? k : KC, mc = m < MC ? (m + MR - 1) / MR * MR : MC, nc = n < NC ? (n + nr - 1) / nr * nr : NC;
    T *pa = pgm_alloc((mc + nc) * kc * sizeof(T));
    if (!pa) return PGM_ERR_MEMORY;
    T *pb = pa + mc * kc;
    for (size_t jc = 0; jc < n; jc += NC) {
        const size_t nj = n - jc < NC ? n - jc : NC;
        for (size_t pc = 0; pc < k; pc += KC) {
            const size_t kp = k - pc < KC ? k - pc : KC;
            PACK(kp, nj, b + pc * brs + jc * bcs, brs, bcs, nr, pb);
            for (size_t ic = 0; ic < m; ic += MC) {
                const size_t mi = m - ic < MC ? m - ic : MC;
                PACK(kp, mi, a + ic * ars + pc * acs, acs, ars, MR, pa);
                for (size_t jr = 0; jr < nj; jr += nr)
                    for (size_t ir = 0; ir < mi; ir += MR) {
                        T *cc = c + (ic + ir) * ldc + jc + jr;
                        const size_t h = mi - ir < MR ? mi - ir : MR, w = nj - jr < nr ? nj - jr : nr;
                        if (h == MR && w == nr) {
                            kt->TILE((int64_t)kp, pa + ir * kp, pb + jr * kp, cc, (int64_t)ldc, &alpha);
                        } else {
                            T tmp[MR * 32] = {0};
                            kt->TILE((int64_t)kp, pa + ir * kp, pb + jr * kp, tmp, (int64_t)nr, &alpha);
                            for (size_t i = 0; i < h; ++i)
                                for (size_t j = 0; j < w; ++j) cc[i * ldc + j] += tmp[i * nr + j];
                        }
                    }
            }
        }
    }
    pgm_free(pa);
    return PGM_OK;
}
#undef T
#undef GEMM
#undef PACK
#undef NR
#undef TILE

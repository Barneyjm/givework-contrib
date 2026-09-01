/* gilbreath_strip.c
 *
 * Exact-integer computation of a vertical STRIP of the prime Gilbreath (Proth)
 * absolute-difference triangle, instrumented to hunt the even-d>=4 obstruction of
 * Chase-Hunter-Tao (arXiv 2607.08712).
 *
 * Triangle:  row 0 = primes p_1=2, p_2=3, ...
 *            T[k][i] = |T[k-1][i+1] - T[k-1][i]|
 * Gilbreath's conjecture: T[k][0] = 1 for all k >= 1.
 *
 * LOCALITY (why strips parallelize): T[k][i] depends only on p_{i+1..i+k+1}. So a strip
 * of columns [start, start+cols) at depth up to `depth` can be computed independently by
 * building a local base row of width (cols+depth) starting at prime index `start`.
 * Chunk the search by disjoint [start,cols) bands => embarrassingly parallel.
 *
 * Per row k we record:
 *   leadcol  = T[k][start]          (for start==0 this is the live Gilbreath check, must be 1)
 *   Z(k)     = longest run of consecutive 0s
 *   B_d(k)   = longest run of consecutive entries all in {0,d}, for each even d>=2
 *              (a "block"; d=2 are the protective walls, d>=4 the rare danger regime)
 * and we LOG every {0,d}-block with d>=4 and length above a threshold: (k, len, d).
 *
 * Sanity checks:
 *   (i)   leadcol==1 for every row when start==0; and dump row 635 (Odlyzko) first 64 entries.
 *   (ii)  recompute one interior entry T[k0][i0] from an independent shifted local base and
 *         require bit-for-bit agreement.
 *   (iii) along {0,2} walls, running |#0 - #2| imbalance must grow ~ sqrt(count) (random-walk
 *         heuristic); we print it and flag loudly if it looks linear.
 *
 * Build:  cc -O2 -o gilbreath_strip gilbreath_strip.c -lm
 * Usage:  ./gilbreath_strip <start> <cols> <depth> [blocklog_min_len=5] [csv_stride=1]
 *
 * All arithmetic is exact on nonnegative integers, carried as int64 to be safe.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define MAXD 4096          /* track B_d exactly for even d up to this; larger lumped as "Bge_big" */

/* ---------- odd-only bit sieve: return first `need` primes as uint32 ---------- */
static uint32_t *sieve_first(long need, long *out_count) {
    if (need < 1) { *out_count = 0; return NULL; }
    /* upper bound for the n-th prime (n>=6): n(ln n + ln ln n); pad 15% + slack */
    double n = (double)need;
    double b = (need < 6) ? 15.0 : n * (log(n) + log(log(n))) * 1.15 + 32.0;
    long bound = (long)b | 1;                 /* make odd */
    uint32_t *primes = NULL;

    for (;;) {                                /* grow bound until we actually collect `need` */
        long nbits = bound / 2 + 1;           /* bit j represents the odd number 2j+1 */
        uint8_t *comp = (uint8_t *)calloc((size_t)(nbits / 8 + 1), 1);
        if (!comp) { fprintf(stderr, "sieve alloc fail\n"); exit(2); }
        for (long i = 3; i * i <= bound; i += 2) {
            long ji = i / 2;
            if (comp[ji >> 3] & (1u << (ji & 7))) continue;   /* i composite */
            for (long m = i * i; m <= bound; m += 2 * i) {
                long jm = m / 2;
                comp[jm >> 3] |= (1u << (jm & 7));
            }
        }
        primes = (uint32_t *)malloc(sizeof(uint32_t) * (size_t)need);
        if (!primes) { fprintf(stderr, "primes alloc fail\n"); exit(2); }
        long cnt = 0;
        primes[cnt++] = 2;
        for (long v = 3; v <= bound && cnt < need; v += 2) {
            long jv = v / 2;
            if (!(comp[jv >> 3] & (1u << (jv & 7)))) primes[cnt++] = (uint32_t)v;
        }
        free(comp);
        if (cnt >= need) { *out_count = cnt; return primes; }
        free(primes);
        bound = (long)(bound * 1.25) | 1;     /* underestimated: retry bigger */
    }
}

/* recompute a single entry T[k0][i0] from an independent local base primes[i0..i0+k0].
   Independent code path from the main rolling loop -> genuine cross-check. */
static long recompute_entry(const uint32_t *primes, long i0, long k0) {
    long w = k0 + 1;
    long *a = (long *)malloc(sizeof(long) * (size_t)w);
    for (long j = 0; j < w; j++) a[j] = (long)primes[i0 + j];
    for (long r = 0; r < k0; r++) {
        long len = w - r;
        for (long j = 0; j < len - 1; j++) {
            long d = a[j + 1] - a[j];
            a[j] = d < 0 ? -d : d;
        }
    }
    long res = a[0];
    free(a);
    return res;
}

int main(int argc, char **argv) {
    if (argc < 4) {
        fprintf(stderr,
          "usage: %s <start> <cols> <depth> [blocklog_min_len=5] [csv_stride=1]\n", argv[0]);
        return 1;
    }
    long start  = atol(argv[1]);
    long cols   = atol(argv[2]);
    long depth  = atol(argv[3]);
    long logmin = argc > 4 ? atol(argv[4]) : 5;
    long stride = argc > 5 ? atol(argv[5]) : 1;
    if (cols < 1 || depth < 1 || start < 0) { fprintf(stderr, "bad args\n"); return 1; }

    long base_w = cols + depth;                    /* local base row width */
    long need   = start + base_w + 1;              /* primes needed */
    long pcount = 0;
    uint32_t *primes = sieve_first(need, &pcount);
    if (pcount < need) { fprintf(stderr, "sieve short\n"); return 2; }

    long *A = (long *)malloc(sizeof(long) * (size_t)base_w);
    for (long j = 0; j < base_w; j++) A[j] = (long)primes[start + j];

    long chk_k = depth / 2; if (chk_k < 1) chk_k = 1;
    long chk_i = cols / 2;  if (chk_i < 0) chk_i = 0;
    long chk_captured = -1;

    double wall0 = 0, wall2 = 0;
    long   wall_flag_linear = 0;

    long global_lead_fail = 0;
    long global_maxd_ge4  = 0;
    long block_count_ge4  = 0;
    long Bmax_global[8]   = {0,0,0,0,0,0,0,0}; /* d=2,4,6,8,10,12,14,>=16 buckets */

    printf("#META start=%ld cols=%ld depth=%ld need=%ld pmax=%u\n",
           start, cols, depth, need, primes[need - 1]);
    printf("#CSV k,win,leadcol,leadok,Zmax,B2,B4,B6,Bge8,maxd,imbalance\n");

    long *Bmax = (long *)malloc(sizeof(long) * (MAXD + 1));

    for (long k = 1; k <= depth; k++) {
        long len = base_w - k;                 /* row k occupies A[0..len-1] */
        for (long j = 0; j < len; j++) {
            long d = A[j + 1] - A[j];
            A[j] = d < 0 ? -d : d;
        }

        long win = len < cols ? len : cols;
        if (win <= 0) break;

        long leadcol = A[0];
        long leadok  = (start == 0) ? (leadcol == 1) : 1;
        if (start == 0 && leadcol != 1) global_lead_fail++;

        if (k == chk_k && chk_i < win) chk_captured = A[chk_i];

        memset(Bmax, 0, sizeof(long) * (MAXD + 1));
        long zrun = 0, Zmax = 0;
        long curlen = 0, curd = 0, ztail = 0;  /* curd=0: block value not yet fixed */
        long maxd_here = 0;
        long Bbig = 0;

        for (long i = 0; i < win; i++) {
            long v = A[i];
            if (v == 0) {
                zrun++; if (zrun > Zmax) Zmax = zrun;
                ztail++;
                curlen++;
                if (curd >= 2) {
                    if (curd <= MAXD) { if (curlen > Bmax[curd]) Bmax[curd] = curlen; }
                    else { if (curlen > Bbig) Bbig = curlen; }
                    if (curd == 2) wall0 += 1.0;
                }
            } else {
                zrun = 0;
                if ((v & 1) == 0) {            /* even nonzero */
                    if (curd == 0)        { curd = v; curlen++; }
                    else if (v == curd)   { curlen++; }
                    else                  { curd = v; curlen = ztail + 1; }
                    if (curd <= MAXD) { if (curlen > Bmax[curd]) Bmax[curd] = curlen; }
                    else { if (curlen > Bbig) Bbig = curlen; }
                    if (curd > maxd_here) maxd_here = curd;
                    if (curd == 2) wall2 += 1.0;
                    ztail = 0;
                } else {                      /* odd -> breaks all {0,d} blocks */
                    curd = 0; curlen = 0; ztail = 0;
                }
            }
        }

        long B2 = Bmax[2], B4 = Bmax[4], B6 = Bmax[6];
        long Bge8 = Bbig;
        for (long d = 8; d <= MAXD; d += 2) if (Bmax[d] > Bge8) Bge8 = Bmax[d];

        for (long d = 4; d <= MAXD; d += 2) {
            if (Bmax[d] >= logmin) {
                printf("#BLOCK %ld,%ld,%ld\n", k, Bmax[d], d);
                block_count_ge4++;
                if (d > global_maxd_ge4) global_maxd_ge4 = d;
                int bi = (d <= 14) ? (int)(d / 2 - 1) : 7;
                if (Bmax[d] > Bmax_global[bi]) Bmax_global[bi] = Bmax[d];
            }
        }
        if (Bbig >= logmin) { block_count_ge4++; if (Bbig > Bmax_global[7]) Bmax_global[7] = Bbig; }
        if (Bmax[2] > Bmax_global[0]) Bmax_global[0] = Bmax[2];

        double wcount = wall0 + wall2;
        double imbalance = fabs(wall0 - wall2);
        if (wcount > 1000 && imbalance > 8.0 * sqrt(wcount)) wall_flag_linear++;

        if (k % stride == 0 || k <= 8 || k == depth) {
            printf("#CSV %ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%ld,%.0f\n",
                   k, win, leadcol, leadok, Zmax, B2, B4, B6, Bge8, maxd_here, imbalance);
        }

        if (start == 0 && k == 635) {
            printf("#ROW635 ");
            long m = win < 64 ? win : 64;
            for (long i = 0; i < m; i++) printf("%ld ", A[i]);
            printf("\n");
        }
    }

    long chk_recomp = -2, chk_ok = -1;
    if (chk_captured >= 0) {
        chk_recomp = recompute_entry(primes, start + chk_i, chk_k);
        chk_ok = (chk_recomp == chk_captured) ? 1 : 0;
    }

    printf("#JSON {\"start\":%ld,\"cols\":%ld,\"depth\":%ld,"
           "\"lead_fail_count\":%ld,\"block_ge4_count\":%ld,\"max_even_d_ge4\":%ld,"
           "\"B2_max\":%ld,\"B4_max\":%ld,\"B6_max\":%ld,\"Bge8_max\":%ld,"
           "\"wall_linear_flags\":%ld,"
           "\"recompute_k\":%ld,\"recompute_i\":%ld,\"recompute_captured\":%ld,"
           "\"recompute_value\":%ld,\"recompute_ok\":%ld}\n",
           start, cols, depth, global_lead_fail, block_count_ge4, global_maxd_ge4,
           Bmax_global[0], Bmax_global[1], Bmax_global[2], Bmax_global[7],
           wall_flag_linear, chk_k, chk_i, chk_captured, chk_recomp, chk_ok);

    free(Bmax); free(A); free(primes);
    return (global_lead_fail || chk_ok == 0) ? 3 : 0;
}

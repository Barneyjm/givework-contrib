/* segmented_gap_sieve.c
 *
 * Segmented odd-only Eratosthenes sieve that counts CONSECUTIVE prime gaps.
 * For each even gap size d in {2,4,...,MAXD} it stores the cumulative count
 * C_d(x) = number of consecutive prime gaps of size d that CLOSE at a prime
 * <= x, snapshotted at NCHK log-spaced checkpoints x in [1000, N].
 *
 * IMPORTANT: this counts CONSECUTIVE gaps (p_{k+1}-p_k), NOT Hardy-Littlewood
 * prime pairs at distance d. Those diverge for d >> log x; the normalization
 * that models out that over-count lives in analyze_gaps.py.
 *
 * Build:  cc -O3 -o gapsieve segmented_gap_sieve.c -lm
 * Run:    ./gapsieve [N] [SEG] [MAXD] [NCHK] > checkpoints.csv
 *   N    : upper bound (default 10000000000 = 1e10)
 *   SEG  : odd slots per segment (default 16777216)
 *   MAXD : max even gap tracked (default 300)
 *   NCHK : number of log-spaced checkpoints (default 200)
 *
 * Output (stdout): CSV header 'x,d,count' then one row per (checkpoint, even d).
 * Validation (stderr): twin(gap2) total to N.
 *   below 1e9  must equal 3424506
 *   below 1e10 must equal 27412679
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef unsigned long long u64;

int main(int argc, char **argv){
    u64 N   = 10000000000ULL;
    u64 SEG = (1ULL<<24);   /* odd slots per segment */
    int MAXD = 300;
    int NCHK = 200;
    if(argc>1) N    = strtoull(argv[1],0,10);
    if(argc>2) SEG  = strtoull(argv[2],0,10);
    if(argc>3) MAXD = atoi(argv[3]);
    if(argc>4) NCHK = atoi(argv[4]);
    if(MAXD < 2) MAXD = 2;
    if(NCHK < 2) NCHK = 2;

    /* base primes up to sqrt(N) */
    u64 root = (u64)sqrtl((long double)N) + 2;
    char *isc = (char*)calloc((size_t)root+1,1);
    if(!isc){ fprintf(stderr,"oom base\n"); return 1; }
    for(u64 i=2;i*i<=root;i++) if(!isc[i]) for(u64 j=i*i;j<=root;j+=i) isc[j]=1;
    u64 nbp=0; for(u64 i=3;i<=root;i+=2) if(!isc[i]) nbp++;
    u64 *bp = (u64*)malloc(sizeof(u64)*(nbp?nbp:1));
    { u64 k=0; for(u64 i=3;i<=root;i+=2) if(!isc[i]) bp[k++]=i; }

    /* log-spaced checkpoints in [1000, N] */
    u64 *ckv = (u64*)malloc(sizeof(u64)*NCHK);
    double lo_l = log(1000.0), hi_l = log((double)N);
    for(int c=0;c<NCHK;c++){
        double t = lo_l + (hi_l-lo_l)*((double)c/(NCHK-1));
        u64 v = (u64)(exp(t)+0.5);
        if(v>N) v=N;
        /* keep strictly increasing */
        if(c>0 && v<=ckv[c-1]) v = ckv[c-1]+1;
        ckv[c]=v;
    }

    u64 *count = (u64*)calloc((size_t)MAXD+1, sizeof(u64));
    u64 *snap  = (u64*)calloc((size_t)NCHK*(MAXD+1), sizeof(u64));
    if(!count||!snap){ fprintf(stderr,"oom counts\n"); return 1; }
    int ci = 0;

    /* prime 2 handled explicitly: gap 2->3 = 1 (odd, ignored for even d) */
    u64 prev = 2;

    char *seg = (char*)malloc((size_t)SEG);
    if(!seg){ fprintf(stderr,"oom seg\n"); return 1; }

    for(u64 base = 3; base <= N; base += 2*SEG){
        memset(seg,0,(size_t)SEG);
        u64 top = base + 2*SEG; if(top>N+1) top = N+1;
        u64 slots = (top - base + 1)/2; if(slots>SEG) slots=SEG;
        for(u64 pi=0; pi<nbp; pi++){
            u64 p = bp[pi];
            if(p*p >= top) break;
            u64 start = p*p;
            if(start < base){
                u64 r = base % p;
                start = base + (r ? (p - r) : 0);
                if((start & 1ULL)==0) start += p; /* force odd multiple */
            }
            for(u64 m=start; m<top; m += 2*p) seg[(m-base)/2] = 1;
        }
        for(u64 i=0;i<slots;i++){
            if(!seg[i]){
                u64 p = base + 2*i;
                while(ci<NCHK && p > ckv[ci]){
                    memcpy(&snap[(size_t)ci*(MAXD+1)], count, (size_t)(MAXD+1)*sizeof(u64));
                    ci++;
                }
                u64 g = p - prev;
                if(g <= (u64)MAXD) count[g]++;
                prev = p;
            }
        }
    }
    while(ci<NCHK){
        memcpy(&snap[(size_t)ci*(MAXD+1)], count, (size_t)(MAXD+1)*sizeof(u64));
        ci++;
    }

    printf("x,d,count\n");
    for(int c=0;c<NCHK;c++)
        for(int d=2; d<=MAXD; d+=2)
            printf("%llu,%d,%llu\n", ckv[c], d, snap[(size_t)c*(MAXD+1)+d]);

    fprintf(stderr,"twin(gap2) total to %llu = %llu\n", N, count[2]);
    fprintf(stderr,"(expect 3424506 at N=1e9, 27412679 at N=1e10)\n");
    return 0;
}

/* legendre_variance.c
 *
 * Test square-anchoring against the short-interval variance law.
 *
 * For each n in [n_lo, n_hi] compute EXACTLY:
 *   C(n)  = pi((n+1)^2) - pi(n^2)             (primes in the open Legendre interval)
 *   E(n)  = integral_{n^2}^{(n+1)^2} dt/ln t   (Simpson's rule)
 *   R(n)  = (C(n) - E(n)) / sqrt(E(n))         (normalized residual)
 * plus K control intervals of identical width L = 2n+1 anchored at non-square
 * integers of the same magnitude, and features of n (n mod 6, omega(n),
 * smallest small prime factor of n^2+1).
 *
 * Analytical target (see README): Var(R(n)) -> 1/2 - ln2/(2 ln n).
 *
 * Build:  cc -O3 -o legendre_variance legendre_variance.c -lm
 * Run:    ./legendre_variance n_lo n_hi [K] [seed] [--check]
 *           K      controls per n            (default 4)
 *           seed   PRNG seed for controls    (default 12345)
 *           --check  additionally recompute pi over [n_lo^2,(n_hi+1)^2] blockwise
 *                    as an INDEPENDENT cross-check of sum C(n).
 *
 * CSV columns:
 *   n,C,E,R,ctrl_mean,ctrl_var,nmod6,omega_n,sf_np1,c0,c1,...,c{K-1}
 * Trailing '#' comment lines carry global sanity numbers.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef uint64_t u64;

static int   *primes = NULL;
static long   nprimes = 0;

/* simple sieve of Eratosthenes up to limit -> global prime list */
static void base_sieve(long limit){
    if(limit < 2) limit = 2;
    char *is = (char*)calloc((size_t)limit+1, 1);   /* is[i]=1 => composite */
    for(long i=2; i*i<=limit; i++)
        if(!is[i])
            for(long j=i*i; j<=limit; j+=i) is[j]=1;
    long c=0;
    for(long i=2;i<=limit;i++) if(!is[i]) c++;
    primes = (int*)malloc(sizeof(int)*(size_t)c);
    nprimes=0;
    for(long i=2;i<=limit;i++) if(!is[i]) primes[nprimes++]=(int)i;
    free(is);
}

/* count primes in [lo,hi] inclusive; needs base primes up to sqrt(hi). */
static long count_primes_in(u64 lo, u64 hi){
    if(hi < 2) return 0;
    if(lo < 2) lo = 2;
    if(lo > hi) return 0;
    u64 size = hi - lo + 1;
    char *seg = (char*)malloc((size_t)size);
    memset(seg, 1, (size_t)size);
    for(long i=0;i<nprimes;i++){
        u64 p = (u64)primes[i];
        if(p*p > hi) break;
        u64 start = ((lo + p - 1)/p) * p;   /* first multiple of p >= lo */
        if(start < p*p) start = p*p;         /* smaller multiples already marked by <p */
        for(u64 j=start; j<=hi; j+=p) seg[j-lo]=0;
    }
    long c=0;
    for(u64 i=0;i<size;i++) if(seg[i]) c++;
    free(seg);
    return c;
}

/* Simpson's rule for integral_a^b dt/ln t with m (even) subintervals. */
static double li_integral(double a, double b, int m){
    if(m % 2) m++;
    double h = (b - a)/m, s = 0.0;
    for(int i=0;i<=m;i++){
        double t = a + i*h;
        double f = 1.0/log(t);
        if(i==0 || i==m) s += f;
        else if(i & 1)    s += 4.0*f;
        else              s += 2.0*f;
    }
    return s * h / 3.0;
}

/* distinct prime factors of n via base primes */
static int omega_of(long n){
    int w=0;
    for(long i=0;i<nprimes && (long)primes[i]*(long)primes[i]<=n;i++){
        if(n % primes[i]==0){ w++; while(n%primes[i]==0) n/=primes[i]; }
    }
    if(n>1) w++;
    return w;
}

/* smallest prime factor of m among primes <= bound, else 0 */
static int small_factor(u64 m, int bound){
    for(long i=0;i<nprimes && primes[i]<=bound;i++)
        if(m % (u64)primes[i]==0) return primes[i];
    return 0;
}

/* xorshift64 PRNG (deterministic controls) */
static u64 rng_state;
static u64 xrand(void){
    u64 x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng_state = x;
    return x;
}

/* independent blockwise pi over [A,B] for the --check cross-check */
static u64 pi_blockwise(u64 A, u64 B){
    if(B < 2) return 0;
    if(A < 2) A = 2;
    const u64 BLK = (u64)1<<24;   /* 16M chars per block */
    u64 total = 0;
    for(u64 lo=A; lo<=B; lo+=BLK){
        u64 hi = lo + BLK - 1;
        if(hi > B) hi = B;
        total += (u64)count_primes_in(lo, hi);
    }
    return total;
}

int main(int argc, char**argv){
    if(argc < 3){
        fprintf(stderr, "usage: %s n_lo n_hi [K] [seed] [--check]\n", argv[0]);
        return 1;
    }
    long n_lo = atol(argv[1]);
    long n_hi = atol(argv[2]);
    int  K    = (argc>3 && argv[3][0]!='-') ? atoi(argv[3]) : 4;
    u64  seed = 12345ULL;
    int  do_check = 0;
    for(int i=3;i<argc;i++){
        if(strcmp(argv[i],"--check")==0) do_check=1;
        else if(i==4 && argv[i][0]!='-') seed=(u64)strtoull(argv[i],NULL,10);
    }
    if(n_lo < 2) n_lo = 2;
    if(K < 0) K = 0;
    rng_state = seed ? seed : 88172645463325252ULL;

    /* base primes up to sqrt(max hi). Controls can reach ~ (n_hi+2)^2, so
       sqrt < n_hi+2 -> sieve to n_hi+2. */
    base_sieve(n_hi + 2);

    printf("n,C,E,R,ctrl_mean,ctrl_var,nmod6,omega_n,sf_np1");
    for(int k=0;k<K;k++) printf(",c%d",k);
    printf("\n");

    long   minC = -1, argminC = -1;
    double sumC = 0.0;

    for(long n=n_lo; n<=n_hi; n++){
        u64 lo = (u64)n*(u64)n + 1;
        u64 hi = (u64)(n+1)*(u64)(n+1) - 1;   /* open interval integers */
        long C = count_primes_in(lo, hi);
        double E = li_integral((double)n*(double)n,
                               (double)(n+1)*(double)(n+1), 64);
        double R = (E>0.0) ? (C - E)/sqrt(E) : 0.0;

        double csum=0.0, csum2=0.0;
        long   cs[64];
        int    Keff = K>64 ? 64 : K;
        for(int k=0;k<Keff;k++){
            u64 off  = 1 + (xrand() % (u64)(2*n));      /* anchor in (n^2, n^2+2n], non-square */
            u64 clo  = (u64)n*(u64)n + off;
            u64 chi  = clo + (u64)(2*n);                 /* width 2n+1 */
            long cc  = count_primes_in(clo, chi);
            cs[k]=cc; csum+=cc; csum2+=(double)cc*cc;
        }
        double cmean = Keff? csum/Keff : 0.0;
        double cvar  = Keff? (csum2/Keff - cmean*cmean) : 0.0;

        int nmod6  = (int)(n % 6);
        int omega  = omega_of(n);
        int sf_np1 = small_factor((u64)n*(u64)n + 1, 50);

        printf("%ld,%ld,%.6f,%.6f,%.6f,%.6f,%d,%d,%d",
               n, C, E, R, cmean, cvar, nmod6, omega, sf_np1);
        for(int k=0;k<Keff;k++) printf(",%ld", cs[k]);
        printf("\n");

        sumC += (double)C;
        if(minC < 0 || C < minC){ minC = C; argminC = n; }
    }

    printf("# min_C=%ld at n=%ld  (Legendre live-check: expect min_C>0)\n", minC, argminC);
    printf("# sum_C=%.0f over n in [%ld,%ld]\n", sumC, n_lo, n_hi);

    if(do_check){
        u64 A = (u64)n_lo*(u64)n_lo + 1;      /* first integer counted (n_lo^2 excluded) */
        u64 B = (u64)(n_hi+1)*(u64)(n_hi+1) - 1;
        u64 ind = pi_blockwise(A, B);
        printf("# independent pi over [%llu,%llu] = %llu ; matches sum_C? %s\n",
               (unsigned long long)A, (unsigned long long)B,
               (unsigned long long)ind,
               ((double)ind==sumC) ? "YES" : "NO");
    }

    free(primes);
    return 0;
}

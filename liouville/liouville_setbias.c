/* liouville_setbias.c -- empirical verifier for the static parity bias B(u)
 *   on the all-large-factors sieve support S_u = { n<=X : P^-(n) > X^(1/u) }.
 * For u in (2,3] every n in S_u is prime (lambda=-1) or a semiprime pq, p,q>z (lambda=+1).
 * Prints, per u: P1=#primes, N2=#semiprimes, N2/P1, prime/semiprime fractions,
 *   and B=(N2-P1)/(N2+P1). Hand-derived asymptotics predict N2/P1 -> ln(u-1) and
 *   B(u)=(ln(u-1)-1)/(ln(u-1)+1). This program EXECUTES that check; it is not run by the
 *   authoring agent (no interpreter available) -- run it on donated CPU.
 *
 * Build:  cc -O2 -o liouville_setbias liouville_setbias.c -lm
 * Run:    ./liouville_setbias 1000000000 2.2 2.5 2.8 3.0
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* odd-only sieve: bit i (i>=0) represents the odd number 2*i+1. bit set => composite. */
static uint8_t *comp;      /* bitset over odd numbers up to X */
static uint64_t Xg;        /* upper bound X */
static uint64_t nodd;      /* number of odd values represented = (X+1)/2 */

static inline int is_comp(uint64_t oddidx){ return (comp[oddidx>>3]>>(oddidx&7))&1; }
static inline void set_comp(uint64_t oddidx){ comp[oddidx>>3] |= (uint8_t)(1u<<(oddidx&7)); }

/* prefix count of primes: cnt[b] = number of primes <= b*BLK. BLK is a power of two. */
#define BLKLOG 16
#define BLK (1u<<BLKLOG)
static uint64_t *pref;      /* size nblk+1 */
static uint64_t nblk;

/* pi(t): number of primes <= t, for 0<=t<=X. Uses pref table + scan of tail block. */
static uint64_t pi_of(uint64_t t){
    if(t<2) return 0;
    if(t>Xg) t=Xg;
    uint64_t blk = t>>BLKLOG;              /* full blocks strictly below t's block boundary */
    uint64_t base = blk<<BLKLOG;           /* pref[blk] counts primes <= base */
    uint64_t c = pref[blk];
    /* add primes in (base, t]. handle 2 separately (only if base<2<=t). */
    if(base<2 && t>=2) c += 1;             /* prime 2 */
    uint64_t start = base<3?3:base+ ( (base&1)?2: 1 ); /* first odd > base (or 3) */
    if(base>=2){ start = base|1; if(start<=base) start+=2; } /* smallest odd > base */
    for(uint64_t m = start; m<=t; m+=2){
        if(m<3) continue;
        uint64_t oi=(m-1)>>1;
        if(!is_comp(oi)) c++;
    }
    return c;
}

int main(int argc, char**argv){
    Xg = (argc>1)? strtoull(argv[1],0,10) : 100000000ULL;
    double defu[4]={2.2,2.5,2.8,3.0};
    int nu; double *us;
    if(argc>2){ nu=argc-2; us=malloc(nu*sizeof(double)); for(int i=0;i<nu;i++) us[i]=atof(argv[2+i]); }
    else { nu=4; us=defu; }

    nodd=(Xg+1)/2;
    uint64_t bytes=(nodd+7)/8;
    comp=calloc(bytes,1);
    if(!comp){ fprintf(stderr,"alloc fail (%llu bytes)\n",(unsigned long long)bytes); return 1; }

    /* sieve odds up to X */
    uint64_t lim=(uint64_t)sqrtl((long double)Xg)+1;
    for(uint64_t m=3; m<=lim; m+=2){
        uint64_t oi=(m-1)>>1;
        if(is_comp(oi)) continue;
        for(uint64_t k=m*m; k<=Xg; k+=2*m) set_comp((k-1)>>1);
    }

    /* build prefix prime counts every BLK */
    nblk = Xg>>BLKLOG;
    pref=calloc(nblk+2,sizeof(uint64_t));
    uint64_t running=0;
    /* count prime 2 into block 0 boundary handling: we count primes <= b*BLK */
    for(uint64_t b=0;b<=nblk;b++){
        uint64_t hi=(uint64_t)b<<BLKLOG; if(hi>Xg) hi=Xg;
        uint64_t lo=(b==0)?0:(((uint64_t)(b-1))<<BLKLOG);
        /* count primes in (lo, hi] */
        uint64_t c=0;
        if(lo<2 && hi>=2) c++;              /* prime 2 */
        uint64_t start = (lo<3)?3:(lo|1); if(start<=lo) start+=2;
        for(uint64_t m=start;m<=hi;m+=2){ if(m<3)continue; if(!is_comp((m-1)>>1)) c++; }
        running+=c; pref[b]=running;
    }

    printf("X = %llu\n", (unsigned long long)Xg);
    printf("%-5s %14s %14s %10s %8s %8s %9s %9s\n",
           "u","P1(primes)","N2(semipr)","N2/P1","f_prime","f_semi","B(emp)","B(pred)");
    for(int i=0;i<nu;i++){
        double u=us[i];
        uint64_t z=(uint64_t)floorl(powl((long double)Xg, 1.0L/u));
        uint64_t sq=(uint64_t)floorl(sqrtl((long double)Xg));
        uint64_t P1 = pi_of(Xg) - pi_of(z);
        /* semiprimes pq<=X, p,q>z, p<q: sum over prime p in (z,sqrt(X)] of pi(X/p)-pi(p) */
        uint64_t N2=0;
        uint64_t start=(z<3)?3:(z|1); if(start<=z) start+=2;
        for(uint64_t p=start; p<=sq; p+=2){
            if(p<3) continue;
            if(is_comp((p-1)>>1)) continue;
            N2 += pi_of(Xg/p) - pi_of(p);
        }
        /* prime squares p^2<=X with p>z : each is a semiprime in S_u */
        N2 += pi_of(sq) - pi_of(z);
        double dP=(double)P1, dN=(double)N2, tot=dP+dN;
        double Bemp = tot>0? (dN-dP)/tot : 0.0;
        double L=log(u-1.0);
        double Bpred=(L-1.0)/(L+1.0);
        printf("%-5.2f %14llu %14llu %10.4f %8.4f %8.4f %9.4f %9.4f\n",
               u,(unsigned long long)P1,(unsigned long long)N2,
               dP>0?dN/dP:0.0, tot>0?dP/tot:0.0, tot>0?dN/tot:0.0, Bemp, Bpred);
    }
    free(comp); free(pref); if(us!=defu) free(us);
    return 0;
}

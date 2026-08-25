/* sieve_rad.c - segmented radical sieve for the RST independence study.
 * Computes rad(n) for n in [lo,hi) and writes them as little-endian uint32
 * to a binary file (hi-lo values). rad(n) <= n <= 1e9 < 2^32 fits in uint32.
 * Chunk the range to cover n <= 1e9 with bounded memory (e.g. 1e8 per chunk).
 * Build: cc -O2 -o sieve_rad sieve_rad.c -lm
 * Usage: ./sieve_rad <lo> <hi> <out.bin>
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

static uint32_t *primes; static long nprimes;

static void build_primes(uint32_t limit){
    char *is = calloc((size_t)limit+1,1);
    primes = malloc(sizeof(uint32_t)*(limit/2+16));
    nprimes = 0;
    for(uint32_t i=2;i<=limit;i++){
        if(!is[i]){ primes[nprimes++]=i;
            for(uint64_t j=(uint64_t)i*i;j<=limit;j+=i) is[j]=1; }
    }
    free(is);
}

int main(int argc,char**argv){
    if(argc<4){ fprintf(stderr,"usage: %s lo hi out.bin\n",argv[0]); return 1; }
    uint64_t lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10);
    if(hi<=lo){ fprintf(stderr,"need hi>lo\n"); return 1; }
    uint64_t len=hi-lo;
    uint32_t root=(uint32_t)(sqrtl((long double)hi))+1;
    build_primes(root);
    uint32_t *rad=malloc(sizeof(uint32_t)*len);
    uint64_t *rem=malloc(sizeof(uint64_t)*len);
    if(!rad||!rem){ fprintf(stderr,"oom (shrink chunk)\n"); return 1; }
    for(uint64_t i=0;i<len;i++){ rad[i]=1; rem[i]=lo+i; }
    for(long k=0;k<nprimes;k++){
        uint64_t p=primes[k];
        uint64_t start=((lo+p-1)/p)*p;
        for(uint64_t m=start;m<hi;m+=p){
            uint64_t i=m-lo;
            rad[i]=(uint32_t)((uint64_t)rad[i]*p);   /* p counted once */
            while(rem[i]%p==0) rem[i]/=p;             /* strip all powers of p */
        }
    }
    FILE*f=fopen(argv[3],"wb"); if(!f){ perror("fopen"); return 1; }
    for(uint64_t i=0;i<len;i++){
        if(rem[i]>1) rad[i]=(uint32_t)((uint64_t)rad[i]*rem[i]); /* leftover prime>root */
        fwrite(&rad[i],4,1,f);
    }
    fclose(f); free(rad); free(rem); free(primes);
    fprintf(stderr,"wrote %llu rad values for [%llu,%llu)\n",
            (unsigned long long)len,(unsigned long long)lo,(unsigned long long)hi);
    return 0;
}

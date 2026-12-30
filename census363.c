/* Erdős #363, two blocks of four consecutive integers.
 *
 * Census of pairs of disjoint blocks [a,a+3], [b,b+3] (1 <= a < b <= N,
 * b - a >= 4) whose combined product is a perfect square.
 *
 * Method (exact): for each integer n let h(n) be the XOR of splitmix64(p)
 * over the primes p occurring to an odd power in n.  For a block start x,
 * H(x) = h(x)^h(x+1)^h(x+2)^h(x+3) is the XOR over primes occurring to an
 * odd power in the block product.  The product of two blocks is a square
 * iff the two blocks have the same squarefree kernel, which implies
 * H(a) == H(b).  So every genuine pair is among the equal-H candidate
 * pairs, and each candidate pair is rechecked exactly by trial-division
 * factorisation of all eight integers.  Fingerprint collisions can only
 * add candidates that the exact recheck rejects; they cannot hide a pair.
 *
 * h(n) is computed by segmented factorisation with primes <= sqrt(N+3);
 * the remaining cofactor is 1 or prime.  Block hashes are written to
 * 64 bucket files (by top 6 bits) per thread in a temporary directory,
 * then each bucket is read back, sorted, and equal-hash groups rechecked.
 *
 * Usage: ./census363 N [tmpdir]
 * Output: one line per genuine pair "PAIR a b", then a summary line.
 */
#define _GNU_SOURCE
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <sys/stat.h>
#ifdef _OPENMP
#include <omp.h>
#else
static int omp_get_thread_num(void){return 0;}
static int omp_get_num_threads(void){return 1;}
static int omp_get_max_threads(void){return 1;}
#endif

static uint64_t splitmix64(uint64_t x){
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

#define NBUCKETS 64
typedef struct __attribute__((packed)) { uint64_t h; uint32_t start; } Entry;

static uint32_t *primes; static uint64_t *weights; static int nprimes;

static int cmp_entry(const void *A, const void *B){
    const Entry *a=A,*b=B;
    if(a->h<b->h) return -1; if(a->h>b->h) return 1;
    if(a->start<b->start) return -1; if(a->start>b->start) return 1;
    return 0;
}

/* Exact parity set of prime factors of block product x(x+1)(x+2)(x+3).
   Returns count; fills out[] sorted with multiplicity parity applied. */
static int block_parity(uint32_t x, uint32_t *out){
    uint32_t fac[64]; int nf=0;
    for(int i=0;i<4;i++){
        uint32_t n=x+i;
        for(int j=0;j<nprimes && (uint64_t)primes[j]*primes[j]<=n;j++){
            uint32_t p=primes[j];
            while(n%p==0){ fac[nf++]=p; n/=p; }
        }
        if(n>1) fac[nf++]=n;
    }
    /* sort fac (insertion, nf small) */
    for(int i=1;i<nf;i++){ uint32_t v=fac[i]; int j=i-1;
        while(j>=0&&fac[j]>v){fac[j+1]=fac[j];j--;} fac[j+1]=v; }
    int m=0;
    for(int i=0;i<nf;){
        int j=i; while(j<nf&&fac[j]==fac[i]) j++;
        if((j-i)&1) out[m++]=fac[i];
        i=j;
    }
    return m;
}
/* Checked temporary-file I/O: any failure is fatal, so a short write
   can never silently drop block hashes from the census. */
static void write_entries(const Entry *buf, size_t n, FILE *f,
                          const char *what){
    if(n && fwrite(buf,sizeof(Entry),n,f)!=n){
        fprintf(stderr,"error: short fwrite to bucket file (%s)\n",what);
        exit(1);
    }
}
static void close_checked(FILE *f, const char *what){
    if(fclose(f)!=0){
        fprintf(stderr,"error: fclose failed (%s)\n",what);
        exit(1);
    }
}
static int genuine_pair(uint32_t a, uint32_t b){
    if(b-a<4) return 0;
    uint32_t pa[64],pb[64];
    int na=block_parity(a,pa), nb=block_parity(b,pb);
    return na==nb && memcmp(pa,pb,na*sizeof(uint32_t))==0;
}

int main(int argc,char**argv){
    if(argc<2){ fprintf(stderr,"usage: %s N [tmpdir]\n",argv[0]); return 2; }
    uint32_t N=(uint32_t)strtoul(argv[1],NULL,10);
    const char *tmpdir = argc>2?argv[2]:".census363-tmp";
    mkdir(tmpdir,0777);
    /* primes up to sqrt(N+3) */
    uint32_t LIM=(uint32_t)sqrt((double)N+3)+1;
    char *comp=calloc(LIM+1,1);
    primes=malloc((LIM+1)*sizeof(uint32_t));
    weights=malloc((LIM+1)*sizeof(uint64_t));
    for(uint32_t i=2;i<=LIM;i++) if(!comp[i]){
        primes[nprimes]=i; weights[nprimes]=splitmix64(i+0x363ULL); nprimes++;
        if((uint64_t)i*i<=LIM) for(uint32_t j=i*i;j<=LIM;j+=i) comp[j]=1;
    }
    int T=omp_get_max_threads();
    fprintf(stderr,"N=%u primes=%d threads=%d tmpdir=%s\n",N,nprimes,T,tmpdir);
    /* phase 1: hash all block starts, bucket to files */
    #pragma omp parallel
    {
        int tid=omp_get_thread_num(), nt=omp_get_num_threads();
        uint32_t lo=1+(uint64_t)(N)*tid/nt, hi=(uint64_t)(N)*(tid+1)/nt;
        if(tid==nt-1) hi=N;
        FILE *bf[NBUCKETS];
        char path[1024];
        for(int b=0;b<NBUCKETS;b++){
            snprintf(path,sizeof path,"%s/t%d-b%02d.bin",tmpdir,tid,b);
            bf[b]=fopen(path,"wb");
            if(!bf[b]){ perror(path); exit(1); }
            setvbuf(bf[b],NULL,_IOFBF,1<<20);
        }
        const uint32_t CH=1<<20;
        uint32_t *rem=malloc((CH+4)*sizeof(uint32_t));
        uint64_t *h=malloc((CH+4)*sizeof(uint64_t));
        Entry *buf[NBUCKETS]; int bufn[NBUCKETS]={0};
        for(int b=0;b<NBUCKETS;b++) buf[b]=malloc(65536*sizeof(Entry));
        for(uint32_t S=lo;S<=hi;){
            uint32_t E=S+CH-1; if(E>hi||E<S) E=hi;
            uint32_t L=S, R=E+3, M=R-L+1;
            for(uint32_t i=0;i<M;i++){ rem[i]=L+i; h[i]=0; }
            for(int j=0;j<nprimes;j++){
                uint32_t p=primes[j]; uint64_t w=weights[j];
                uint32_t first=(L+p-1)/p*p;
                for(uint32_t m=first;m<=R;m+=p){
                    uint32_t idx=m-L, x=rem[idx];
                    int par=0;
                    do{ x/=p; par^=1; }while(x%p==0);
                    if(par) h[idx]^=w;
                    rem[idx]=x;
                }
            }
            for(uint32_t i=0;i<M;i++) if(rem[i]>1) h[i]^=splitmix64(rem[i]+0x363ULL);
            for(uint32_t x=S;x<=E;x++){
                uint32_t i=x-L;
                uint64_t H=h[i]^h[i+1]^h[i+2]^h[i+3];
                int b=(int)(H>>58);
                buf[b][bufn[b]].h=H; buf[b][bufn[b]].start=x; bufn[b]++;
                if(bufn[b]==65536){ write_entries(buf[b],bufn[b],bf[b],"phase 1"); bufn[b]=0; }
            }
            if(E==hi) break; S=E+1;
        }
        for(int b=0;b<NBUCKETS;b++){
            if(bufn[b]) write_entries(buf[b],bufn[b],bf[b],"phase 1 flush");
            close_checked(bf[b],"phase 1 bucket"); free(buf[b]);
        }
        free(rem); free(h);
    }
    /* phase 2: sort each bucket, recheck equal-hash groups exactly */
    long long candidates=0, pairs=0;
    for(int b=0;b<NBUCKETS;b++){
        size_t total=0;
        char path[1024];
        for(int t=0;t<T;t++){
            snprintf(path,sizeof path,"%s/t%d-b%02d.bin",tmpdir,t,b);
            struct stat st; if(stat(path,&st)==0) total+=st.st_size/sizeof(Entry);
        }
        Entry *arr=malloc((total?total:1)*sizeof(Entry)); size_t off=0;
        for(int t=0;t<T;t++){
            snprintf(path,sizeof path,"%s/t%d-b%02d.bin",tmpdir,t,b);
            struct stat st;
            if(stat(path,&st)!=0){ perror(path); return 1; }
            size_t want=(size_t)st.st_size/sizeof(Entry);
            FILE *f=fopen(path,"rb");
            if(!f){ perror(path); return 1; }
            if(fread(arr+off,sizeof(Entry),want,f)!=want){
                fprintf(stderr,"error: short fread from %s\n",path);
                return 1;
            }
            off+=want;
            if(fclose(f)!=0){ perror(path); return 1; }
            if(remove(path)!=0) perror(path); /* data already read */
        }
        if(off!=total){
            fprintf(stderr,"error: bucket %d read %zu of %zu entries\n",
                    b,off,total);
            return 1;
        }
        qsort(arr,total,sizeof(Entry),cmp_entry);
        for(size_t i=0;i<total;){
            size_t j=i+1; while(j<total&&arr[j].h==arr[i].h) j++;
            for(size_t u=i;u<j;u++) for(size_t v=u+1;v<j;v++){
                candidates++;
                uint32_t a=arr[u].start, bb=arr[v].start;
                if(a>bb){uint32_t tmp=a;a=bb;bb=tmp;}
                if(genuine_pair(a,bb)){ printf("PAIR %u %u\n",a,bb); pairs++; }
            }
            i=j;
        }
        free(arr);
    }
    printf("SUMMARY N=%u candidate_pairs=%lld genuine_pairs=%lld\n",N,candidates,pairs);
    return 0;
}

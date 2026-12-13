// LABS n=178 fast tabu search (AVX2)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>

#define N 178
#define OFF 256
#define ASZ 1024
#define KMAX 192   /* 12*16, covers k=1..192 (>177 contributes 0) */

static short Az[ASZ];     /* Az[OFF+i] = a_i, zeros elsewhere */
static short Rz[ASZ];     /* Rz[OFF+i] = Az[OFF-i] (mirror) */
static short Cz[ASZ];     /* Cz[k] = C_k for k=1..N-1, zero otherwise */
static int   a[N+2];
static long long E;
static int best_a[N+2];
static long long best_E;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static inline int hsum32(__m256i v){
    __m128i lo = _mm256_castsi256_si128(v);
    __m128i hi = _mm256_extracti128_si256(v,1);
    __m128i s = _mm_add_epi32(lo,hi);
    s = _mm_hadd_epi32(s,s);
    s = _mm_hadd_epi32(s,s);
    return _mm_cvtsi128_si32(s);
}

static void load_a(void){
    memset(Az,0,sizeof(Az)); memset(Rz,0,sizeof(Rz));
    for (int i=1;i<=N;i++){ Az[OFF+i]=(short)a[i]; Rz[OFF-i]=(short)a[i]; }
}

static long long recompute_E(void){
    long long e=0;
    for (int k=1;k<N;k++){
        int c=0;
        for (int i=1;i+k<=N;i++) c += a[i]*a[i+k];
        Cz[k]=(short)c;
        e += (long long)c*c;
    }
    return e;
}

/* delta energy for flipping position p (single bit) */
static inline long long delta_p(int p){
    const short *fw = Az + OFF + p;
    const short *bw = Rz + OFF - p;
    __m256i a1 = _mm256_setzero_si256();
    __m256i a2 = _mm256_setzero_si256();
    for (int k=1;k<=KMAX;k+=16){
        __m256i s1 = _mm256_loadu_si256((const __m256i*)(fw+k));
        __m256i s2 = _mm256_loadu_si256((const __m256i*)(bw+k));
        __m256i s  = _mm256_add_epi16(s1,s2);
        __m256i c  = _mm256_loadu_si256((const __m256i*)(Cz+k));
        a1 = _mm256_add_epi32(a1,_mm256_madd_epi16(s,c));
        a2 = _mm256_add_epi32(a2,_mm256_madd_epi16(s,s));
    }
    return -4LL*a[p]*hsum32(a1) + 4LL*hsum32(a2);
}

static void apply_p(int p){
    const short *fw = Az + OFF + p;
    int two_ap = 2*a[p];
    long long e=0;
    for (int k=1;k<N;k++){
        int d = -two_ap*(fw[k]+fw[-k]);
        int nv = Cz[k]+d;
        Cz[k]=(short)nv;
        e += (long long)nv*nv;
    }
    E=e;
    a[p]=-a[p];
    Az[OFF+p]=(short)a[p]; Rz[OFF-p]=(short)a[p];
}

static void save_best(const char*path){
    FILE*f=fopen(path,"w");
    for (int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):10.0;
    rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
    const char*outpath = argc>3?argv[3]:"best_seq.txt";
    int staglim = argc>4?atoi(argv[4]):3000;
    int tenure = argc>5?atoi(argv[5]):(N/2);
    int perturb = argc>6?atoi(argv[6]):0; /* >0: ILS from best with this many random flips */
    const char*seedpath = argc>7?argv[7]:0;
    int seed_a[N+2]; int have_seed=0;
    if (seedpath){ FILE*f=fopen(seedpath,"r"); if(f){ char buf[4096]; int m=0;
        while(fgets(buf,sizeof buf,f)){ for(char*c=buf;*c;c++){ if(*c=='+'||*c=='-'){ if(m<N) seed_a[++m]=(*c=='+')?1:-1; } } }
        fclose(f); if(m==N) have_seed=1; } }

    clock_t t0=clock();
    int tabu[N+2];
    long long dE[N+2];
    best_E=-1;
    long long iters=0, restarts=0;
    long long itbase=0;

    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        restarts++;
        if (have_seed && best_E<0){
            memcpy(a,seed_a,sizeof(a));
            if (perturb>0) for (int t=0;t<perturb;t++){ int p=1+rndi(N); a[p]=-a[p]; }
        } else if (perturb>0 && best_E>0){
            memcpy(a,best_a,sizeof(a));
            for (int t=0;t<perturb;t++){ int p=1+rndi(N); a[p]=-a[p]; }
        } else {
            for (int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
        }
        load_a();
        E=recompute_E();
        for (int i=0;i<=N+1;i++) tabu[i]=-1;
        if (best_E<0 || E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); save_best(outpath); }
        int stag=0;
        long long it=0;
        while (stag<staglim){
            it++;
            long long bd=0; int bp=-1;
            long long bd2=0; int bp2=-1;
            for (int p=1;p<=N;p++){
                long long d = delta_p(p);
                dE[p]=d;
                if (tabu[p]<=it){
                    if (bp<0 || d<bd){ bd=d; bp=p; }
                }
                if (bp2<0 || d<bd2){ bd2=d; bp2=p; }
            }
            int ch;
            if (bp>=0) ch = (E+bd < best_E)? bp : bp;
            else ch = (E+bd2<best_E)? bp2 : bp2;
            if (ch<0) break;
            apply_p(ch);
            tabu[ch] = it + tenure + rndi(tenure+2);
            if (E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); save_best(outpath); stag=0; }
            else stag++;
            iters++;
        }
        itbase+=it;
    }
    fprintf(stderr,"best_E=%lld iters=%lld restarts=%lld\n",best_E,iters,restarts);
    /* final verification from scratch */
    memcpy(a,best_a,sizeof(a));
    long long e=0;
    for (int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; e+=(long long)c*c; }
    fprintf(stderr,"verify E=%lld\n",e);
    save_best(outpath);
    printf("%lld\n",e);
    return 0;
}

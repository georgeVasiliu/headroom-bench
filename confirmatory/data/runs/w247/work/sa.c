#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define M 89

static signed char a[N];
static long long C[N]; /* C[k], k=1..N-1 */
static long long Ecur;

static unsigned long long rngstate;
static inline unsigned long long rnd64(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rndint(int n){ return (int)(rnd64() % (unsigned)n); }

static void init_C(void){
    for(int k=1;k<N;k++){
        long long s=0;
        for(int i=0;i+k<N;i++) s += (long long)a[i]*a[i+k];
        C[k]=s;
    }
    Ecur=0; for(int k=1;k<N;k++) Ecur += C[k]*C[k];
}

static inline long long dE_flip(int p){
    int ap = a[p];
    long long d=0;
    for(int k=1;k<N;k++){
        int s=0;
        int j=p+k; if(j<N) s += a[j];
        j=p-k; if(j>=0) s += a[j];
        long long dd = -2LL*ap*s;
        long long c = C[k]+dd;
        d += c*c - C[k]*C[k];
    }
    return d;
}
static inline void apply_flip(int p){
    int ap=a[p];
    for(int k=1;k<N;k++){
        int s=0;
        int j=p+k; if(j<N) s += a[j];
        j=p-k; if(j>=0) s += a[j];
        C[k] += -2LL*ap*s;
    }
    a[p] = (signed char)(-ap);
}
static void recompute_E(void){ Ecur=0; for(int k=1;k<N;k++) Ecur += C[k]*C[k]; }

static long long bestE;
static signed char besta[N];

static void save_best(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void load_seq(const char*path){
    FILE*f=fopen(path,"r");
    if(!f) return;
    int c, i=0;
    while((c=fgetc(f))!=EOF && i<N){
        if(c=='+'){a[i]=1;i++;}
        else if(c=='-'){a[i]=-1;i++;}
    }
    fclose(f);
    if(i<N){ /* fallback random */ for(int j=0;j<N;j++) a[j]= (rnd64()&1)?1:-1; }
}
static void random_seq(void){ for(int i=0;i<N;i++) a[i]= (rnd64()&1)?1:-1; }
static void skew_random(void){
    for(int i=0;i<M;i++){ int v=(rnd64()&1)?1:-1; a[M-1-i]=v; a[M+i]=(signed char)(((i&1)?-v:v)); }
}
static void make_skew(void){
    /* derive skew-symmetric sequence from first half */
    for(int i=0;i<M;i++){ int v=a[M-1-i]; a[M+i]=(signed char)(((i&1)?-v:v)); }
}

int main(int argc,char**argv){
    /* args: mode seed totalflips T0 T1 initfile(optional, "-" for none) outfile */
    int mode = atoi(argv[1]);
    rngstate = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)strtoull(argv[2],0,10)*0x2545F4914F6CDD1DULL;
    if(!rngstate) rngstate=12345;
    long long total = atoll(argv[3]);
    double T0=atof(argv[4]), T1=atof(argv[5]);
    const char* initf = argv[6];
    const char* out = argv[7];

    if(strcmp(initf,"-")==0){ if(mode==1) skew_random(); else random_seq(); }
    else { load_seq(initf); if(mode==1) make_skew(); }
    init_C();
    bestE=Ecur; memcpy(besta,a,N);
    if(bestE==0) return 0;

    /* exponential acceptance table */
    static double exptab[1024];
    double T=T0;
    for(int i=0;i<1024;i++) exptab[i]=exp(-(double)i/T);
    long long lasttab=0;

    long long nacc=0, ntot=0;
    for(long long it=0; it<total; it++){
        if((it & 1023)==0){
            double frac = (double)it/(double)total;
            T = T0*pow(T1/T0, frac);
            for(int i=0;i<1024;i++) exptab[i]=exp(-(double)i/T);
        }
        int p;
        long long d;
        if(mode==1){
            int j=rndint(M); int p1=j, p2=N-1-j;
            long long d1=dE_flip(p1); apply_flip(p1);
            long long d2=dE_flip(p2); apply_flip(p2);
            d=d1+d2;
            if(d>0 && (d>=1024 || (double)(rnd64()>>11)*(1.0/9007199254740992.0) > exptab[d])){
                apply_flip(p1); apply_flip(p2);
                continue;
            }
            Ecur += d; nacc++;
            if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); }
        } else {
            p=rndint(N);
            d=dE_flip(p);
            if(d>0 && (d>=1024 || (double)(rnd64()>>11)*(1.0/9007199254740992.0) > exptab[d])){
                continue;
            }
            apply_flip(p); Ecur+=d; nacc++;
            if(Ecur<bestE){ bestE=Ecur; memcpy(besta,a,N); }
        }
    }
    recompute_E();
    fprintf(stderr,"mode=%d seed=%s bestE=%lld curE=%lld acc=%lld\n",mode,argv[2],bestE,Ecur,nacc);
    save_best(out);
    printf("%lld\n",bestE);
    return 0;
}

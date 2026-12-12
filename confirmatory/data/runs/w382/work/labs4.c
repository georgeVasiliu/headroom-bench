#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#include <immintrin.h>

#define N 178
#define WN (5*N)

static int a[N];
static int W[WN];
static int Mr[4*N];
static int C[N];
static long long E;
static unsigned long long rs;
static const char *outpath="/work/solution.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void syncall(void){
    memset(W,0,sizeof(W)); memset(Mr,0,sizeof(Mr));
    for(int i=0;i<N;i++){ W[2*N+i]=a[i]; Mr[2*N-i]=a[i]; }
}
static long long computeE(void){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
    return e;
}

/* combined delta for flipping i and j (j may equal i) */
static inline long long pair_delta(int i,int j){
    int ai=W[2*N+i];
    int aj=(j==i)?0:W[2*N+j];
    const int *pki=W+2*N+i,*mki=Mr+(2*N-i);
    const int *pkj=(j==i)?W+2*N+i:W+2*N+j, *mkj=(j==i)?Mr+(2*N-i):Mr+(2*N-j);
    __m256i vai=_mm256_set1_epi32(ai), vaj=_mm256_set1_epi32(aj), v2=_mm256_set1_epi32(-2);
    __m256i vs1=_mm256_setzero_si256(),vs2=_mm256_setzero_si256();
    int k=1;
    for(;k+8<=N;k+=8){
        __m256i t=_mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(pki+k)),
                                   _mm256_loadu_si256((const __m256i*)(mki+k)));
        __m256i u=_mm256_add_epi32(_mm256_loadu_si256((const __m256i*)(pkj+k)),
                                   _mm256_loadu_si256((const __m256i*)(mkj+k)));
        __m256i D=_mm256_mullo_epi32(_mm256_add_epi32(_mm256_mullo_epi32(t,vai),
                                                      _mm256_mullo_epi32(u,vaj)),v2);
        __m256i c=_mm256_loadu_si256((const __m256i*)(C+k));
        vs1=_mm256_add_epi32(vs1,_mm256_mullo_epi32(c,D));
        vs2=_mm256_add_epi32(vs2,_mm256_mullo_epi32(D,D));
    }
    int s1=0,s2=0;
    { int tmp[8]; _mm256_storeu_si256((__m256i*)tmp,vs1); for(int q=0;q<8;q++) s1+=tmp[q];
      _mm256_storeu_si256((__m256i*)tmp,vs2); for(int q=0;q<8;q++) s2+=tmp[q]; }
    for(;k<N;k++){ int t=pki[k]+mki[k], u=pkj[k]+mkj[k]; int D=-2*(ai*t+aj*u); s1+=C[k]*D; s2+=D*D; }
    long long d=2LL*s1+s2;
    if(j!=i){
        int k0=i>j?i-j:j-i;
        int t0=(i-k0>=0?W[2*N+i-k0]:0)+(i+k0<N?W[2*N+i+k0]:0);
        int u0=(j-k0>=0?W[2*N+j-k0]:0)+(j+k0<N?W[2*N+j+k0]:0);
        int D0=-2*(ai*t0+aj*u0);
        long long corr=4LL*ai*aj;
        d-=2LL*C[k0]*D0+(long long)D0*D0;
        int Dn=D0+(int)corr;
        d+=2LL*C[k0]*Dn+(long long)Dn*Dn;
    }
    return d;
}
static inline void pair_apply(int i,int j,long long d){
    int ai=W[2*N+i];
    int aj=(j==i)?0:W[2*N+j];
    const int *pki=W+2*N+i,*mki=Mr+(2*N-i);
    const int *pkj=(j==i)?W+2*N+i:W+2*N+j, *mkj=(j==i)?Mr+(2*N-i):Mr+(2*N-j);
    for(int k=1;k<N;k++){ int t=pki[k]+mki[k], u=pkj[k]+mkj[k]; C[k]+=-2*(ai*t+aj*u); }
    if(j!=i){
        int k0=i>j?i-j:j-i;
        int t0=(i-k0>=0?W[2*N+i-k0]:0)+(i+k0<N?W[2*N+i+k0]:0);
        int u0=(j-k0>=0?W[2*N+j-k0]:0)+(j+k0<N?W[2*N+j+k0]:0);
        int D0=-2*(ai*t0+aj*u0);
        C[k0]+=4*ai*aj; /* D0 already added above */
    }
    a[i]=-a[i]; W[2*N+i]=-W[2*N+i]; Mr[2*N-i]=W[2*N+i];
    if(j!=i){ a[j]=-a[j]; W[2*N+j]=-W[2*N+j]; Mr[2*N-j]=W[2*N+j]; }
    E+=d;
}

static long long bestE; static int besta[N];
static void savebest(const char *p){
    FILE *f=fopen(p,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void setbest(long long e){ bestE=e; memcpy(besta,a,sizeof(a)); savebest(outpath); }

/* subspace: free bits a[0], a[89], and pairs (p,178-p) p=1..88 with a[178-p]=(-1)^(p-1) a[p] */
static int mi_[90], mj_[90];
static void buildmoves(void){
    int m=0; mi_[m]=0; mj_[m]=0; m++;
    mi_[m]=89; mj_[m]=89; m++;
    for(int p=1;p<=88;p++){ mi_[m]=p; mj_[m]=178-p; m++; }
}
static void sub_randominit(void){
    for(int p=0;p<89;p++) a[p]=(xr()&1)?1:-1;
    a[89]=(xr()&1)?1:-1;
    for(int p=1;p<=88;p++){ int s=((p-1)&1)?-1:1; a[178-p]=s*a[p]; }
    syncall(); E=computeE();
}

int main(int argc,char**argv){
    unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
    double timelimit=argc>2?atof(argv[2]):5.0;
    long long stagnation=argc>3?atoll(argv[3]):100000;
    int tl=argc>4?atoi(argv[4]):10, th=argc>5?atoi(argv[5]):20;
    int mode=argc>6?atoi(argv[6]):1;
    if(argc>7) outpath=argv[7];
    buildmoves();
    rs=seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs) rs=88172645463325252ULL;
    for(int i=0;i<100;i++) xr();
    int tabu[200]; memset(tabu,0,sizeof(tabu));
    int nmoves = (mode==1)?90:N;
    /* seed file */
    bestE=LLONG_MAX;
    FILE *f=fopen("/work/seed.txt","r");
    if(f){ char buf[4096]; int n=0,c;
        while((c=fgetc(f))!=EOF&&n<4096){ if(c=='+')buf[n++]=1; else if(c=='-')buf[n++]=-1; }
        fclose(f);
        if(n==N){ memcpy(a,buf,sizeof(a)); syncall(); E=computeE(); setbest(E); }
    }
    if(bestE==LLONG_MAX){ if(mode==1) sub_randominit(); else { for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1; syncall(); E=computeE(); } setbest(E); }
    double t0=(double)clock()/CLOCKS_PER_SEC;
    long long iter=0,lastimprove=0;
    while(1){
        if((iter&511)==0 && (double)clock()/CLOCKS_PER_SEC-t0>timelimit) break;
        iter++;
        int bi=-1; long long bd=LLONG_MAX; int bj=0;
        for(int m=0;m<nmoves;m++){
            int i,j;
            if(mode==1){ i=mi_[m]; j=mj_[m]; } else { i=m; j=m; }
            long long d=pair_delta(i,j);
            if(tabu[m]>=iter && !(E+d<bestE)) continue;
            if(d<bd){ bd=d; bi=i; bj=j; }
        }
        if(bi<0){ int m=rnd(nmoves); if(mode==1){bi=mi_[m];bj=mj_[m];} else {bi=m;bj=m;} bd=pair_delta(bi,bj); }
        pair_apply(bi,bj,bd);
        { int m=0; if(mode==1){ m=(bi==0)?0:((bi==89)?1:(bi)); } else m=bi;
          tabu[m]=iter+tl+rnd(th-tl+1); }
#ifdef SELFTEST
        { long long e2=computeE(); if(e2!=E){ fprintf(stderr,"MISMATCH E=%lld recompute=%lld iter=%lld\n",E,e2,iter); return 1; } }
#endif
        if(E<bestE){ setbest(E); lastimprove=iter; }
        if(iter-lastimprove>stagnation){
            if(mode==1) sub_randominit(); else { for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1; syncall(); E=computeE(); }
            lastimprove=iter; memset(tabu,0,sizeof(tabu));
        }
    }
    double dt=(double)clock()/CLOCKS_PER_SEC-t0;
    fprintf(stderr,"best=%lld steps=%lld rate=%.0f/s\n",bestE,iter,iter/dt);
    return 0;
}

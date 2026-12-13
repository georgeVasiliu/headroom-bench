#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define N 178

static int A[2*N], R[2*N], C[N];
static int E;
static int gbestE, bestA[N];
static unsigned long long rs;
static const char *outPath;
static double tlimit,t0;
static long long GITER;

static inline unsigned long long xr(void){
    unsigned long long x=rs; x^=x>>12; x^=x<<25; x^=x>>27; rs=x;
    return x*2685821657736338717ULL;
}
static inline int rndint(int n){ return (int)((xr()>>33)%(unsigned)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void recompute(void){
    for(int k=1;k<N;k++){ int t=0; for(int i=0;i+k<N;i++) t+=A[i]*A[i+k]; C[k]=t; }
    int e=0; for(int k=1;k<N;k++) e+=C[k]*C[k]; E=e;
}
static void setSeq(const int *src){
    for(int i=0;i<N;i++) A[i]=src[i];
    for(int i=0;i<N;i++) R[i]=A[N-1-i];
    for(int i=N;i<2*N;i++){A[i]=0;R[i]=0;}
    recompute();
}
static void saveBest(void){
    FILE *f=fopen(outPath,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
/* fused: returns dE and applies the flip */
static inline int flipDelta(int j){
    const int aj=A[j], p=j, q=N-1-j;
    int d=0;
    for(int k=1;k<N;k++){ int t=A[p+k]+R[q+k]; d += t*t - aj*C[k]*t; C[k] += -2*aj*t; }
    A[j]=-aj; R[q]=-aj;
    return 4*d;
}

static int B;            /* block size */
static int saveC[N];
static int blk[16], orig[16];

/* optimize over the subspace of bits blk[0..B-1]; move to best config found.
   returns 1 if the new E is better than the old E */
static int blockMove(void){
    for(int i=0;i<B;i++) blk[i]=rndint(N);
    /* dedupe (cheap): if duplicates, resample that slot */
    for(int i=0;i<B;i++)
        for(int j=0;j<i;j++) if(blk[i]==blk[j]){ blk[i]=rndint(N); j=-1; }
    for(int i=0;i<B;i++) orig[i]=A[blk[i]];
    int oldE=E;
    int bestVal=E, bestState=0;
    memcpy(saveC,C,sizeof(C));
    int n2=1<<B;
    for(int t=1;t<n2;t++){
        int g=t^(t>>1), pg=(t-1)^((t-1)>>1);
        int diff=g^pg;
        int bi=__builtin_ctz((unsigned)diff);
        E += flipDelta(blk[bi]);
        if(E<bestVal){ bestVal=E; bestState=g; memcpy(saveC,C,sizeof(C)); }
    }
    /* restore best state */
    E=bestVal;
    memcpy(C,saveC,sizeof(C));
    for(int i=0;i<B;i++){
        int v = ((bestState>>i)&1) ? -orig[i] : orig[i];
        A[blk[i]]=v; R[N-1-blk[i]]=v;
    }
    GITER++;
    return (E<oldE);
}

int main(int argc,char**argv){
    tlimit=(argc>1)?atof(argv[1]):10.0;
    rs=(argc>2)?strtoull(argv[2],0,10):12345ULL; if(!rs) rs=7;
    outPath=(argc>3)?argv[3]:"best.txt";
    B=(argc>4)?atoi(argv[4]):8;
    int patience=(argc>5)?atoi(argv[5]):200;
    int kmax=(argc>6)?atoi(argv[6]):6;
    int haveSeed=0;
    if(argc>7){
        FILE *f=fopen(argv[7],"r");
        if(f){ int i=0,c,t[N];
            while((c=fgetc(f))!=EOF&&i<N){ if(c=='+')t[i++]=1; else if(c=='-')t[i++]=-1; }
            fclose(f); if(i==N){ memcpy(bestA,t,sizeof(t)); haveSeed=1; } }
    }
    if(!haveSeed) for(int i=0;i<N;i++) bestA[i]=(xr()&1)?1:-1;
    setSeq(bestA); gbestE=E; saveBest();

    t0=now(); double lastRep=0;
    int t[N];
    while(now()-t0<tlimit){
        /* descend by block moves from current */
        int noimp=0;
        while(noimp<patience){
            if(now()-t0>=tlimit) break;
            if(blockMove()){ noimp=0; }
            else noimp++;
            if(E<gbestE){ gbestE=E; memcpy(bestA,A,sizeof(int)*N); saveBest(); }
        }
        /* perturb */
        memcpy(t,A,sizeof(int)*N);
        int kk=2+(int)(xr()%(unsigned)kmax);
        for(int u=0;u<kk;u++){ int j=rndint(N); t[j]=-t[j]; }
        setSeq(t);
        if(E>gbestE+ (gbestE/8) ){ setSeq(bestA); }
        double el=now()-t0;
        if(el-lastRep>2.0){ lastRep=el; fprintf(stderr,"t=%.0f gbest=%d moves=%lld\n",el,gbestE,GITER); }
    }
    fprintf(stderr,"FINAL E=%d score=%lld moves=%lld time=%.2f\n",gbestE,(long long)(15842000000LL/gbestE),GITER,now()-t0);
    return 0;
}

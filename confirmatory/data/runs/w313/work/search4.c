#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define N 178
#define MAXS 8

typedef struct {
    int a[2*N], r[2*N];
    int C[N];
    int E;
    int tabu[N];
    long long iter, lastImp;
} S;

static S SS[MAXS];
static unsigned long long rs;
static int gbestE, bestA[N];
static const char *outPath;
static double tlimit,t0;
static long long GITER;

static inline unsigned long long xr(void){
    unsigned long long x=rs; x^=x>>12; x^=x<<25; x^=x>>27; rs=x;
    return x*2685821657736338717ULL;
}
static inline int rndint(int n){ return (int)((xr()>>33)%(unsigned)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_PROCESS_CPUTIME_ID,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void recompute(S *s){
    int *restrict A=s->a,*restrict C=s->C;
    for(int k=1;k<N;k++){ int t=0; for(int i=0;i+k<N;i++) t+=A[i]*A[i+k]; C[k]=t; }
    int e=0; for(int k=1;k<N;k++) e+=C[k]*C[k]; s->E=e;
}
static void setSeq(S *s,const int *src){
    for(int i=0;i<N;i++) s->a[i]=src[i];
    for(int i=0;i<N;i++) s->r[i]=s->a[N-1-i];
    for(int i=N;i<2*N;i++){s->a[i]=0;s->r[i]=0;}
    recompute(s);
    memset(s->tabu,0,sizeof(s->tabu));
    s->iter=0; s->lastImp=0;
}
static void saveBest(void){
    FILE *f=fopen(outPath,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline int deltaE(const S *s,int j){
    const int aj=s->a[j], p=j, q=N-1-j;
    const int *restrict A=s->a,*restrict R=s->r,*restrict C=s->C;
    int d=0;
    for(int k=1;k<N;k++){ int t=A[p+k]+R[q+k]; d += t*t - aj*C[k]*t; }
    return 4*d;
}
static inline void applyFlip(S *s,int j){
    const int aj=s->a[j], p=j, q=N-1-j;
    int *restrict A=s->a,*restrict R=s->r,*restrict C=s->C;
    for(int k=1;k<N;k++){ int t=A[p+k]+R[q+k]; C[k]+=-2*aj*t; }
    A[j]=-aj; R[q]=-aj;
}

/* tenure params */
static int TL,TH,STALL,RMODE;

static int runBlock(S *s,long long niter){
    for(long long it=0; it<niter; it++){
        if((it&127)==0 && now()-t0>tlimit) return 1;
        int bj=-1,bd=INT_MAX;
        for(int j=0;j<N;j++){
            int d=deltaE(s,j);
            if(s->tabu[j]>s->iter && s->E+d>=gbestE) continue;
            if(d<bd){bd=d;bj=j;}
        }
        if(bj<0){ for(int j=0;j<N;j++){int d=deltaE(s,j); if(d<bd){bd=d;bj=j;}} }
        applyFlip(s,bj);
        s->E+=bd;
        s->tabu[bj]=(int)(s->iter+TL+(int)(xr()%(unsigned)(TH-TL+1)));
        s->iter++; GITER++;
        if(s->E<gbestE){ gbestE=s->E; memcpy(bestA,s->a,sizeof(int)*N); saveBest(); s->lastImp=s->iter; }
        if(STALL>0 && s->iter-s->lastImp>STALL){
            s->lastImp=s->iter;
            int t[N];
            if((RMODE&1) && (xr()&1)){
                memcpy(t,bestA,sizeof(int)*N);
                int str=2+(int)(xr()%25);
                for(int u=0;u<str;u++){int j=rndint(N); t[j]=-t[j];}
            } else {
                for(int i=0;i<N;i++) t[i]=(xr()&1)?1:-1;
            }
            setSeq(s,t);
        }
    }
    return 0;
}

int main(int argc,char**argv){
    tlimit=(argc>1)?atof(argv[1]):10.0;
    rs=(argc>2)?strtoull(argv[2],0,10):12345ULL; if(!rs) rs=7;
    outPath=(argc>3)?argv[3]:"best.txt";
    int K=(argc>4)?atoi(argv[4]):1; if(K<1)K=1; if(K>MAXS)K=MAXS;
    long long BLOCK=(argc>5)?atoll(argv[5]):2000;
    TL=(argc>6)?atoi(argv[6]):8;
    TH=(argc>7)?atoi(argv[7]):16;
    STALL=(argc>8)?atoi(argv[8]):0;
    RMODE=(argc>9)?atoi(argv[9]):1;
    int haveSeed=0;
    if(argc>10){
        FILE *f=fopen(argv[10],"r");
        if(f){ int i=0,c,t[N];
            while((c=fgetc(f))!=EOF&&i<N){ if(c=='+')t[i++]=1; else if(c=='-')t[i++]=-1; }
            fclose(f); if(i==N){ memcpy(bestA,t,sizeof(t)); haveSeed=1; } }
    }
    if(!haveSeed) for(int i=0;i<N;i++) bestA[i]=(xr()&1)?1:-1;
    { S tmp; setSeq(&tmp,bestA); gbestE=tmp.E; }
    saveBest();
    for(int k=0;k<K;k++){
        if(k==0) setSeq(&SS[k],bestA); else {
            int t[N]; for(int i=0;i<N;i++) t[i]=(xr()&1)?1:-1; setSeq(&SS[k],t);
        }
        if(SS[k].E<gbestE){ gbestE=SS[k].E; memcpy(bestA,SS[k].a,sizeof(int)*N); saveBest(); }
    }
    t0=now(); double lastRep=0;
    int done=0;
    while(!done){
        for(int k=0;k<K;k++){ if(runBlock(&SS[k],BLOCK)){done=1;break;} }
        double el=now()-t0;
        if(el-lastRep>2.0){ lastRep=el; fprintf(stderr,"t=%.0f gbest=%d iters=%lld rate=%.0f/s\n",el,gbestE,GITER,GITER/el); }
    }
    fprintf(stderr,"FINAL E=%d score=%lld iters=%lld time=%.2f\n",gbestE,(long long)(15842000000LL/gbestE),GITER,now()-t0);
    return 0;
}

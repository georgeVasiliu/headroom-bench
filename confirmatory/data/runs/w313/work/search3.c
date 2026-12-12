#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>

#define N 178

static int A[2*N], R[2*N], C[N];
static int E;
static int gbestE, bestA[N];
static unsigned long long rs;
static const char *outPath;
static double tlimit,t0;

static inline unsigned long long xr(void){
    unsigned long long x = rs;
    x ^= x >> 12; x ^= x << 25; x ^= x >> 27;
    rs = x;
    return x * 2685821657736338717ULL;
}
static inline int rndint(int n){ return (int)((xr() >> 33) % (unsigned)n); }
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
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
static inline int deltaE(int j){
    const int aj=A[j], p=j, q=N-1-j;
    int d=0;
    for(int k=1;k<N;k++){ int t=A[p+k]+R[q+k]; d += t*t - aj*C[k]*t; }
    return 4*d;
}
static inline void applyFlip(int j){
    const int aj=A[j], p=j, q=N-1-j;
    for(int k=1;k<N;k++){ int t=A[p+k]+R[q+k]; C[k] += -2*aj*t; }
    A[j]=-aj; R[q]=-aj;
}

static void note(void){
    if(E<gbestE){ gbestE=E; memcpy(bestA,A,sizeof(int)*N); saveBest(); }
}

int main(int argc,char**argv){
    tlimit=(argc>1)?atof(argv[1]):10.0;
    rs=(argc>2)?strtoull(argv[2],0,10):1234567ULL; if(!rs) rs=99;
    outPath=(argc>3)?argv[3]:"best.txt";
    int mode=(argc>4)?atoi(argv[4]):1;      /* 1 = threshold accepting SA */
    double T0=(argc>5)?atof(argv[5]):300.0;
    double Tf=(argc>6)?atof(argv[6]):10.0;
    long long M=(argc>7)?atoll(argv[7]):2000000LL;  /* steps per anneal */
    double alpha = pow(Tf/T0, 1.0/(double)M);
    long long total=0;

    /* init random */
    int t[N]; for(int i=0;i<N;i++) t[i]=(xr()&1)?1:-1;
    setSeq(t);
    gbestE=E; memcpy(bestA,A,sizeof(int)*N); saveBest();

    t0=now();
    double lastRep=0;
    for(;;){
        if(now()-t0>tlimit) break;
        if(mode==1){
            /* anneal from current (or from gbest perturbed) */
            if(xr()&1){ memcpy(t,bestA,sizeof(int)*N); int str=3+(int)(xr()%25);
                        for(int u=0;u<str;u++){int j=rndint(N); t[j]=-t[j];} setSeq(t); }
            else { for(int i=0;i<N;i++) t[i]=(xr()&1)?1:-1; setSeq(t); }
            double T=T0;
            for(long long s=0;s<M;s++){
                if((s&1023)==0 && now()-t0>tlimit) break;
                int j=rndint(N);
                int d=deltaE(j);
                if(d<=T){ applyFlip(j); E+=d; note(); }
                T*=alpha;
            }
        } else if(mode==2){
            /* Metropolis SA */
            double T=T0;
            for(long long s=0;s<M;s++){
                if((s&1023)==0 && now()-t0>tlimit) break;
                int j=rndint(N);
                int d=deltaE(j);
                if(d<=0 || rnd01()<exp(-(double)d/T)){ applyFlip(j); E+=d; note(); }
                T*=alpha;
            }
        } else {
            /* greedy descent from random */
            for(int i=0;i<N;i++) t[i]=(xr()&1)?1:-1; setSeq(t);
            int improved=1;
            while(improved){
                improved=0; int bj=-1,bd=0;
                for(int j=0;j<N;j++){ int d=deltaE(j); if(d<bd){bd=d;bj=j;} }
                if(bj>=0){ applyFlip(bj); E+=bd; note(); improved=1; }
            }
        }
        total++;
        if(now()-t0-lastRep>1.0){ lastRep=now()-t0; fprintf(stderr,"t=%.0f runs=%lld gbest=%d\n",lastRep,total,gbestE); }
    }
    fprintf(stderr,"FINAL E=%d score=%lld runs=%lld time=%.2f\n",gbestE,(long long)(15842000000LL/gbestE),total,now()-t0);
    return 0;
}

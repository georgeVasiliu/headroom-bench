#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 178

static int a[N+2], C[N+2], dc[N+2];
static int E;
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (uint64_t)m); }
static inline double rndd(void){ return (double)(rnd()>>11) * (1.0/9007199254740992.0); }

static int bestA[N+2], gBest;

static void initE(void){
    E=0;
    for(int k=1;k<N;k++){
        int s=0;
        for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k];
        C[k]=s; E+=s*s;
    }
}
static inline int delta_store(int j){
    int aj=a[j], de=0;
    for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=1) s+=a[j-k];
        if(j+k<=N) s+=a[j+k];
        int d=-2*aj*s;
        dc[k]=d;
        de+=(2*C[k]+d)*d;
    }
    return de;
}
static inline void apply_stored(int j){
    int de=0;
    for(int k=1;k<N;k++){ de+=(2*C[k]+dc[k])*dc[k]; C[k]+=dc[k]; }
    E+=de; a[j]=-a[j];
}
static void save(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    f=fopen("/work/solution.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"SAVED E=%d MF=%.3f\n",gBest,15842.0/gBest);
}
static int trueE(void){ int e=0; for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; e+=s*s; } return e; }
static inline void check_best(void){ if(E<gBest){ int t=trueE(); if(t<gBest){ gBest=t; memcpy(bestA,a,sizeof(int)*(N+2)); save(); } } }
static void descend(void){
    for(;;){
        int bj=-1,bd=0;
        for(int j=1;j<=N;j++){
            int de=delta_store(j);
            if(bj<0||de<bd){ bj=j; bd=de; }
        }
        if(bd>=0) break;
        apply_stored(bj);
        check_best();
    }
}

int main(int argc, char **argv){
    double total = argc>1?atof(argv[1]):60.0;
    long seed = argc>2?atol(argv[2]):1;
    double T0 = argc>3?atof(argv[3]):300.0;
    double Tmin = argc>4?atof(argv[4]):0.5;
    double frac = argc>5?atof(argv[5]):0.93;   /* fraction of time for anneal */
    rs=(uint64_t)seed*2654435761ULL+88172645463325252ULL;
    for(int i=0;i<20;i++) rnd();
    FILE *f=fopen("/work/best.txt","r");
    int have=0;
    if(f){
        char buf[4096];
        if(fgets(buf,sizeof buf,f)){
            int n=0;
            for(char *p=buf;*p&&n<N;p++){ if(*p=='+')a[++n]=1; else if(*p=='-')a[++n]=-1; }
            if(n==N) have=1;
        }
        fclose(f);
    }
    if(!have) for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    initE();
    gBest=E; memcpy(bestA,a,sizeof(int)*(N+2));
    fprintf(stderr,"start E=%d\n",E);
    clock_t t0=clock();
    double budget=total*frac;
    long since=0;
    for(;;){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>=budget) break;
        double T=T0*pow(Tmin/T0, el/budget);
        double invT=1.0/T;
        int j=1+rndint(N);
        int de=delta_store(j);
        if(de<=0) apply_stored(j);
        else if(rndd()<exp(-(double)de*invT)) apply_stored(j);
        if(E<gBest){ gBest=E; memcpy(bestA,a,sizeof(int)*(N+2)); save(); }
        if(++since>=2000000L){
            since=0;
            int sa[N+2], sC[N+2]; int sE=E;
            memcpy(sa,a,sizeof(int)*(N+2)); memcpy(sC,C,sizeof(int)*(N+2));
            memcpy(a,bestA,sizeof(int)*(N+2)); initE(); descend();
            memcpy(a,sa,sizeof(int)*(N+2)); memcpy(C,sC,sizeof(int)*(N+2)); E=sE;
        }
    }
    memcpy(a,bestA,sizeof(int)*(N+2)); initE(); descend();
    printf("bestE=%d MF=%.3f\n",gBest,15842.0/gBest);
    return 0;
}

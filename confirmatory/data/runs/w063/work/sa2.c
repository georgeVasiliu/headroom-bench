#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NK (N-1)

static int a[N];
static int C[NK+1];
static int dC[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

static int Ecur,bestE;
static int besta[N];
static char fname[256];

static void computeC(void){
    for(int k=1;k<=NK;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s;}
    Ecur=0; for(int k=1;k<=NK;k++) Ecur+=C[k]*C[k];
}
static void save(void){
    FILE*f=fopen(fname,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline int evalFlip(int i,int *d){
    int ai=a[i]; int dE=0;
    for(int k=1;k<=NK;k++){
        int s=0;
        if(i+k<N) s+=a[i+k];
        if(i-k>=0) s+=a[i-k];
        int dd=-2*ai*s; d[k]=dd;
        dE += 2*C[k]*dd + dd*dd;
    }
    return dE;
}
static inline void applyFlip(int i,int *d){
    for(int k=1;k<=NK;k++) C[k]+=d[k];
    a[i]=-a[i];
}
static void greedy(void){
    int improved=1;
    while(improved){
        improved=0;
        for(int i=0;i<N;i++){
            int dE=evalFlip(i,dC);
            if(dE<0){ applyFlip(i,dC); Ecur+=dE; improved=1; }
        }
    }
    if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 7;
    strcpy(fname, argc>3? argv[3] : "best.txt");
    double a0 = argc>4? atof(argv[4]) : 0.05;
    double a1 = argc>5? atof(argv[5]) : 0.008;
    clock_t t0=clock();
    bestE=1<<30;
    FILE *f=fopen(fname,"r");
    if(f){
        char buf[512]; int n=0;
        while(fgets(buf,sizeof buf,f)){
            for(char*p=buf;*p;p++){ if(*p=='+'){ if(n<N)a[n++]=1; } else if(*p=='-'){ if(n<N)a[n++]=-1; } }
        }
        fclose(f);
        if(n==N){ computeC(); if(Ecur<bestE){bestE=Ecur; memcpy(besta,a,sizeof a);} }
    }
    long long iter=0; int restart=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        restart++;
        if(bestE<(1<<30) && (restart%4)!=0){
            memcpy(a,besta,sizeof a);
            int m = 6 + rnd(N/3);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else {
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
        }
        computeC();
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
        int S = 100000 + rnd(100000);
        double f0 = pow(a1/a0, 1.0/S);
        double T, Tf = a0;
        for(int s=0;s<S;s++){
            iter++;
            if((iter&511)==0){
                el=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el>tlimit) goto done;
            }
            Tf *= f0;
            T = Tf*Ecur;
            if(T<0.5) T=0.5;
            int i=rnd(N);
            int dE=evalFlip(i,dC);
            if(dE<=0 || rndd()<exp(-(double)dE/T)){
                applyFlip(i,dC); Ecur+=dE;
                if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
            }
        }
        greedy();
    }
done:
    fprintf(stderr,"bestE=%d score=%lld restarts=%d iters=%lld\n",bestE,(long long)(15842000000LL/bestE),restart,iter);
    return 0;
}

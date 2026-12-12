#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define NK (N-1)
#define OFF N
#define APL (3*N)

static int a[N];
static int ap[APL];
static int C[NK+1];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static int Ecur,bestE;
static int besta[N];
static char fname[256];

static void computeC(void){
    for(int i=0;i<N;i++) ap[OFF+i]=a[i];
    for(int k=1;k<=NK;k++){int s=0;for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s;}
    Ecur=0; for(int k=1;k<=NK;k++) Ecur+=C[k]*C[k];
}
static void save(void){
    FILE*f=fopen(fname,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline int dEval(int i){
    int ai=a[i],P=0,R=0;
    const int *lo=ap+OFF+i;
    for(int k=1;k<=NK;k++){
        int s=lo[-k]+lo[k];
        P+=C[k]*s; R+=s*s;
    }
    return -4*ai*P+4*R;
}
static inline void doFlip(int i,int dE){
    Ecur+=dE;
    a[i]=-a[i]; ap[OFF+i]=a[i];
    int ai=a[i];
    for(int k=1;k<=NK;k++){
        int s=ap[OFF+i-k]+ap[OFF+i+k];
        C[k]+= 2*ai*s;
    }
}
/* exhaustive best-improvement 2-opt descent; returns 1 if improved */
static int twoOpt(void){
    int any=0;
    for(;;){
        int bi=-1,bj=-1,bv=0;
        for(int i=0;i<N;i++){
            int di=dEval(i); doFlip(i,di);
            for(int j=i+1;j<N;j++){
                int dj=dEval(j);
                int tot=di+dj;
                if(tot<bv){bv=tot;bi=i;bj=j;}
            }
            doFlip(i,-di);
        }
        if(bi<0) break;
        int di=dEval(bi); doFlip(bi,di);
        int dj=dEval(bj); doFlip(bj,dj);
        any=1;
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
    }
    return any;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 7;
    strcpy(fname, argc>3? argv[3] : "best.txt");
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
    int runs=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        runs++;
        if(runs>1){
            memcpy(a,besta,sizeof a);
            int m = 2 + rnd(30);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else {
            memcpy(a,besta,sizeof a);
        }
        computeC();
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
        twoOpt();
        fprintf(stderr,"run %d E=%d best=%d t=%.1f\n",runs,Ecur,bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);
    }
    fprintf(stderr,"FINAL bestE=%d score=%lld runs=%d\n",bestE,(long long)(15842000000LL/bestE),runs);
    return 0;
}

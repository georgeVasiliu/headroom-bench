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
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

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
/* returns dE for flipping i */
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

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 7;
    strcpy(fname, argc>3? argv[3] : "best.txt");
    double thr0 = argc>4? atof(argv[4]) : 200.0;
    double thr1 = argc>5? atof(argv[5]) : 0.0;
    int S = argc>6? atoi(argv[6]) : 3000000;
    int mode = argc>7? atoi(argv[7]) : 0;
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
    int cur[N];
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        restart++;
        if(bestE<(1<<30) && (restart%5)!=0){
            memcpy(a,besta,sizeof a);
            int m = 2 + rnd(10);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else if (bestE<(1<<30) && (restart%5)==0) {
            memcpy(a,besta,sizeof a);
            int m = 20 + rnd(40);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else {
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
        }
        computeC();
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
        double thr=thr0;
        for(int s=0;s<S;s++){
            iter++;
            if((iter&255)==0){
                el=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el>tlimit) goto done;
            }
            double T=0;
            if(mode==1){ T = thr0*Ecur*pow(0.02, (double)s/S); }
            else if((s&1023)==0){ thr = thr0 + (thr1-thr0)*((double)s/S); }
            int i=rnd(N);
            int dE=dEval(i);
            if(dE<=0 || (mode==1? rndd()<exp(-(double)dE/T) : dE<=thr)){
                doFlip(i,dE);
                if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
            }
        }
    }
done:
    { int Cs[NK+1]; long Ec=0; for(int k=1;k<=NK;k++){int t=0;for(int i=0;i+k<N;i++) t+=a[i]*a[i+k]; Cs[k]=t; Ec+=t*t;}
      if(Ec!=Ecur) fprintf(stderr,"MISMATCH %ld vs %d\n",Ec,Ecur); }
    fprintf(stderr,"bestE=%d score=%lld restarts=%d iters=%lld\n",bestE,(long long)(15842000000LL/bestE),restart,iter);
    return 0;
}

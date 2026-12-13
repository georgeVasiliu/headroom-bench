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

static int Ecur;
static int bestE;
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
    int ai=a[i];
    int dE=0;
    int lo = (i<NK)?1:i-NK; /* not used */
    for(int k=1;k<=NK;k++){
        int s=0;
        if(i+k<N) s+=a[i+k];
        if(i-k>=0) s+=a[i-k];
        int dd = -2*ai*s;
        d[k]=dd;
        dE += 2*C[k]*dd + dd*dd;
    }
    return dE;
}

static inline void applyFlip(int i,int *d){
    for(int k=1;k<=NK;k++) C[k]+=d[k];
    a[i]=-a[i];
}

static double Tcur;
static inline int accept(int dE){
    if(dE<=0) return 1;
    double p = exp(-(double)dE/Tcur);
    return rndd()<p;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 1;
    strcpy(fname, argc>3? argv[3] : "best.txt");
    clock_t t0=clock();
    bestE=1<<30;
    /* read existing best if present */
    FILE *f=fopen(fname,"r");
    if(f){
        char buf[512]; int n=0;
        while(fgets(buf,sizeof buf,f)){
            for(char*p=buf;*p;p++){ if(*p=='+'){ if(n<N)a[n++]=1; } else if(*p=='-'){ if(n<N)a[n++]=-1; } }
        }
        fclose(f);
        if(n==N){ computeC(); if(Ecur<bestE){bestE=Ecur; memcpy(besta,a,sizeof a);} }
    }
    long long iter=0;
    int restart=0;
    while(1){
        if((iter&1023)==0){
            double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
            if(el>tlimit) break;
        }
        restart++;
        /* init: random, or perturb best after first few restarts */
        if(bestE<(1<<30) && (restart%3)!=0){
            memcpy(a,besta,sizeof a);
            int m = 8 + rnd(N/4);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else {
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
        }
        computeC();
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
        Tcur = 6.0;
        int S = 200000 + rnd(200000);
        for(int s=0;s<S;s++){
            iter++;
            if((iter&1023)==0){
                double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el>tlimit) goto done;
            }
            int i=rnd(N);
            int dE=evalFlip(i,dC);
            if(accept(dE)){
                applyFlip(i,dC);
                Ecur+=dE;
                if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
            }
            Tcur *= 0.99999;
            if(Tcur<0.15) Tcur=0.15;
        }
        /* polish: greedy descent */
        {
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
    }
done:
    fprintf(stderr,"bestE=%d  score=%lld  restarts=%d iters=%lld\n",bestE,(long long)(15842000000LL/bestE),restart,iter);
    return 0;
}

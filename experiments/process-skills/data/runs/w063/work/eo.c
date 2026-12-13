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
static int dE[N];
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
static void allDelta(void){
    for(int i=0;i<N;i++){
        int ai=a[i],P=0,R=0;
        const int *lo=ap+OFF+i, *hi=ap+OFF+i;
        for(int k=1;k<=NK;k++){
            int s=lo[-k]+hi[k];
            P+=C[k]*s; R+=s*s;
        }
        dE[i]=-4*ai*P+4*R;
    }
}
static inline void flip(int i){
    Ecur+=dE[i];
    a[i]=-a[i]; ap[OFF+i]=a[i];
    int ai=a[i];
    /* new C[k] = C[k] + dd, dd = -2*ai*s where s = a[i-k]+a[i+k] (using new ai value) */
    for(int k=1;k<=NK;k++){
        int s=ap[OFF+i-k]+ap[OFF+i+k];
        C[k]+= 2*ai*s;
    }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 30.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]) : 12345)*2654435761ULL + 7;
    strcpy(fname, argc>3? argv[3] : "best.txt");
    int ten1 = argc>4? atoi(argv[4]) : 6;
    int ten2 = argc>5? atoi(argv[5]) : 16;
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
    int tabu[N];
    int eo = argc>8? atoi(argv[8]) : 0;
    double tau = argc>9? atof(argv[9]) : 1.4;
    double cum[N]; double wsum=0; for(int r=1;r<=N;r++){ cum[r-1]=pow((double)r,-tau); wsum+=cum[r-1]; } for(int r=0;r<N;r++) cum[r]/=wsum;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlimit) break;
        restart++;
        if(bestE<(1<<30) && (restart%2)!=0){
            memcpy(a,besta,sizeof a);
            int m = 3 + rnd(12);
            for(int t=0;t<m;t++){ int i=rnd(N); a[i]=-a[i]; }
        } else {
            for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1;
        }
        computeC();
        if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();}
        memset(tabu,0,sizeof tabu);
        long long it=0;
        int lastImp=0;
        int maxIter = argc>6? atoi(argv[6]) : 200000;
        int stag = argc>7? atoi(argv[7]) : 20000;
        for(it=0; it<maxIter; it++){
            iter++;
            if((iter&63)==0){
                el=(double)(clock()-t0)/CLOCKS_PER_SEC;
                if(el>tlimit) goto done;
            }
            allDelta();
            int bi=-1;
            if(eo){
                /* sort indices by dE ascending */
                int idx[N];
                for(int i=0;i<N;i++) idx[i]=i;
                for(int i=1;i<N;i++){ int v=idx[i],dv=dE[v],j=i-1; while(j>=0&&dE[idx[j]]>dv){idx[j+1]=idx[j];j--;} idx[j+1]=v; }
                double u=rndd(); int r=1;
                double acc=cum[0];
                while(r<N && acc<u){ acc+=cum[r]; r++; }
                bi=idx[r-1];
            } else {
                int bv=1<<30;
                for(int i=0;i<N;i++){
                    if(tabu[i]>it && !(Ecur+dE[i]<bestE)) continue;
                    if(dE[i]<bv){bv=dE[i];bi=i;}
                }
                if(bi<0) bi=rnd(N);
            }
            flip(bi);
            tabu[bi]=it+ten1+rnd(ten2-ten1+1);
            if(Ecur<bestE){bestE=Ecur;memcpy(besta,a,sizeof a);save();lastImp=it;}
            if(it-lastImp>stag) break;
        }
    }
done:
    fprintf(stderr,"bestE=%d score=%lld restarts=%d iters=%lld\n",bestE,(long long)(15842000000LL/bestE),restart,iter);
    return 0;
}

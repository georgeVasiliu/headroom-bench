#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N];
static int pos[N][N];
static int rs[N];
static int stamp[N]; static int curstamp=0;

static inline int twocyc(int r,int s){
    curstamp++;
    int cnt=0;
    const int* Ls=L[s]; const int* pr=pos[r];
    for(int c=0;c<N;c++){
        if(stamp[c]==curstamp) continue;
        int x=c,len=0;
        while(stamp[x]!=curstamp){ stamp[x]=curstamp; x=pr[Ls[x]]; len++; }
        if(len==2)cnt++;
    }
    return cnt;
}
static void recompute_row(int r){
    int t=0; for(int s=0;s<N;s++) if(s!=r) t+=twocyc(r,s);
    rs[r]=t;
}
static int total_score(void){
    int t=0; for(int r=0;r<N;r++) t+=rs[r]; return t/2;
}
static void load(const char* fn){
    FILE* f=fopen(fn,"r");
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad read\n");exit(1);}
    fclose(f);
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) pos[r][L[r][c]]=c;
    for(int r=0;r<N;r++) recompute_row(r);
}
static void save(const char* fn,int* M){
    FILE* f=fopen(fn,"w");
    for(int r=0;r<N;r++){for(int c=0;c<N;c++){fprintf(f,"%d%c",M[r*N+c],c==N-1?'\n':' ');}}
    fclose(f);
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
    if(argc<5){fprintf(stderr,"usage: %s seed out seconds T0 [T1]\n",argv[0]);return 1;}
    const char* seedf=argv[1]; const char* outf=argv[2];
    double budget=atof(argv[3]);
    double T0=atof(argv[4]); double T1=argc>5?atof(argv[5]):0.01;
    load(seedf);
    int cur=total_score();
    int best=cur; static int bestL[N][N]; memcpy(bestL,L,sizeof L);
    save(outf,&bestL[0][0]);
    fprintf(stderr,"start %d\n",cur);
    unsigned long long rng=88172645463325252ULL;
    #define RND (rng^=rng<<13,rng^=rng>>7,rng^=rng<<17,rng)
    double t0=now(); double T=T0;
    long long iters=0, acc=0;
    int cyc[N];
    while(1){
        double el=now()-t0;
        if(el>budget) break;
        // temperature schedule: geometric in "progress", restart each cycle
        double frac=el/budget;
        T=T0*pow(T1/T0,frac);
        int r=RND%N, s=RND%N; if(r==s) continue;
        if(r>s){int t=r;r=s;s=t;}
        // pi[c] = pos[r][L[s][c]]
        int pi[N]; for(int c=0;c<N;c++) pi[c]=pos[r][L[s][c]];
        int c0=RND%N;
        int k=0; int x=c0;
        do{ cyc[k++]=x; x=pi[x]; }while(x!=c0);
        // swap rows r,s on cyc
        for(int i=0;i<k;i++){int c=cyc[i]; int a=L[r][c],b=L[s][c]; L[r][c]=b; L[s][c]=a; pos[r][b]=c; pos[s][a]=c;}
        int ors=rs[r], oss=rs[s];
        recompute_row(r); recompute_row(s);
        int delta=(rs[r]+rs[s])-(ors+oss);
        int accept = delta>=0;
        if(!accept){ double u=(double)(RND>>11)*(1.0/9007199254740992.0); if(u<exp(delta/T)) accept=1; }
        iters++;
        if(accept){ cur+=delta; acc++; if(cur>best){best=cur;memcpy(bestL,L,sizeof L); save(outf,&bestL[0][0]); fprintf(stderr,"best %d at %.1fs\n",best,el);} }
        else {
            for(int i=0;i<k;i++){int c=cyc[i]; int a=L[r][c],b=L[s][c]; L[r][c]=b; L[s][c]=a; pos[r][b]=c; pos[s][a]=c;}
            rs[r]=ors; rs[s]=oss;
        }
    }
    fprintf(stderr,"done best=%d iters=%lld acc=%lld\n",best,iters,acc);
    save(outf,&bestL[0][0]);
    printf("%d\n",best);
    return 0;
}

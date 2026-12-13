#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
static int A[N*N];
static int xs[N];
static long long h[N];

static unsigned long long rs;
static inline unsigned long long rnd64(void){ unsigned long long z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long long computeE(void){
    long long E=0;
    for(int i=0;i<N;i++){ long long r=0; const int*Ai=A+i*N; for(int j=0;j<N;j++) r+= (long long)Ai[j]*xs[j]; E += r*xs[i]; }
    return E;
}
static long long computeE_direct(void){
    long long E=0;
    for(int d=1;d<=N;d++){ long long s=0; for(int i=d;i<=N;i+=d){ s+=xs[i-1]; E+=s*s; } }
    return E;
}
static void setH(void){ for(int i=0;i<N;i++){ long long r=0; const int*Ai=A+i*N; for(int j=0;j<N;j++) r+=(long long)Ai[j]*xs[j]; h[i]=r; } }

static long long bestE;
static char bests[N+1];
static const char* outpath="/work/best.txt";
static void saveBest(void){
    FILE*f=fopen(outpath,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(bests[i]?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    double timelimit = argc>1?atof(argv[1]):20.0;
    rs = argc>2?strtoull(argv[2],0,10):12345ULL;
    const char* initf = argc>3?argv[3]:"";
    // build A
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){
        int q=N/d;
        for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){
            int mx = i>j?i:j;
            A[(i-1)*N+(j-1)] += q - mx/d + 1;
        }
    }
    // init x
    if(initf[0]){
        FILE*f=fopen(initf,"r"); int k=0,c;
        while((c=fgetc(f))!=EOF && k<N){ if(c=='+') xs[k++]=1; else if(c=='-') xs[k++]=-1; }
        fclose(f);
        if(k!=N){ fprintf(stderr,"init parse %d\n",k); return 1; }
    } else {
        for(int i=0;i<N;i++) xs[i]= (rnd64()&1)?1:-1;
    }
    long long Ec=computeE(), Ed=computeE_direct();
    fprintf(stderr,"check quad=%lld direct=%lld\n",Ec,Ed);
    if(Ec!=Ed) return 1;
    setH();
    bestE=Ec; for(int i=0;i<N;i++) bests[i]= xs[i]>0;
    saveBest();
    double t0=now();
    int L=3000;
    long long *hist=malloc(sizeof(long long)*L);
    for(int i=0;i<L;i++) hist[i]=Ec;
    int v=0; long long E=Ec; long long iters=0;
    int stall=0;
    while(1){
        if((iters&0xFFFF)==0 && now()-t0>timelimit) break;
        iters++;
        int i=rndint(N);
        long long diag=A[i*N+i];
        long long delta = -2*xs[i]*(h[i]-diag*xs[i]);
        long long newE=E+delta;
        if(newE<=hist[v] || newE<=E){
            // apply
            int xi=xs[i];
            const int*Ai=A+i*N;
            for(int j=0;j<N;j++) h[j]-= 2*xi*(long long)Ai[j];
            xs[i]=-xi; E=newE;
            if(E<bestE){ bestE=E; for(int k=0;k<N;k++) bests[k]=xs[k]>0; saveBest(); }
        }
        hist[v]=E; v++; if(v==L)v=0;
    }
    // final greedy descent
    int improved=1;
    while(improved){ improved=0;
        for(int i=0;i<N;i++){
            long long delta = -2*xs[i]*(h[i]-A[i*N+i]*xs[i]);
            if(delta<0){ int xi=xs[i]; const int*Ai=A+i*N; for(int j=0;j<N;j++) h[j]-=2*xi*(long long)Ai[j]; xs[i]=-xi; E+=delta; improved=1; }
        }
    }
    if(E<bestE){ bestE=E; for(int k=0;k<N;k++) bests[k]=xs[k]>0; saveBest(); }
    fprintf(stderr,"final E=%lld iters=%lld time=%.1f\n",bestE,iters,now()-t0);
    printf("%lld\n",bestE);
    return 0;
}

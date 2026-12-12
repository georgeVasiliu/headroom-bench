#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define N 650
#define MAXN 650

static int A[MAXN][MAXN];
static signed char x[MAXN];
static long long y[MAXN];
static long long del[MAXN];
static long long Ecur;
static int tabu[MAXN];

static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd64()%(unsigned)n); }

static long long energy_direct(const signed char *v){
    long long s=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=v[i-1]; s+=t*t; } }
    return s;
}
static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1; d<=N; d++){
        int k=N/d;
        for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){
            int mx=a>b?a:b;
            A[a*d-1][b*d-1] += k-mx+1;
        }
    }
}
static void recompute(void){
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)A[i][j]*x[j]; y[i]=s; }
    Ecur=0; for(int i=0;i<N;i++){ del[i] = -4LL*x[i]*y[i] + 4LL*A[i][i]; Ecur += y[i]*x[i]; }
}
static inline void doflip(int i){
    Ecur += del[i];
    int xi = x[i];
    const int *row = A[i];
    for(int j=0;j<N;j++){ y[j] -= 2LL*xi*row[j]; }
    x[i] = -xi;
    for(int j=0;j<N;j++){ if(j!=i) del[j] += 8LL*xi*x[j]*row[j]; }
    del[i] = -4LL*x[i]*y[i] + 4LL*A[i][i];
}
static long long bestE; static signed char bestx[MAXN];
static void savebest(void){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    rs=88172645463325252ULL;
    if(argc>1) rs^=(unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    int restarts = argc>2? atoi(argv[2]) : 40;
    long long iters = argc>3? atoll(argv[3]) : 300000;
    buildA();
    bestE = (long long)1e18;
    for(int r=0;r<restarts;r++){
        for(int i=0;i<N;i++) x[i] = (rnd64()&1)?1:-1;
        if(r>0 && (r%3)==0){ /* start from best perturbed */
            memcpy(x,bestx,N);
            int fl = 5+rndn(20);
            for(int t=0;t<fl;t++) x[rndn(N)] *= -1;
        }
        recompute();
        for(int i=0;i<N;i++) tabu[i]=0;
        for(long long it=0; it<iters; it++){
            int bi=-1; long long bd=0;
            for(int j=0;j<N;j++){
                if(tabu[j]>it && !(Ecur+del[j]<bestE)) continue;
                if(bi<0 || del[j]<bd){ bd=del[j]; bi=j; }
            }
            if(bi<0){ for(int j=0;j<N;j++) if(bi<0||del[j]<bd){bd=del[j];bi=j;} }
            doflip(bi);
            tabu[bi] = it + 8 + rndn(12);
            if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); }
        }
        printf("restart %d done best=%lld\n",r,bestE); fflush(stdout);
    }
    printf("FINAL best=%lld direct=%lld\n",bestE,energy_direct(bestx));
    return 0;
}

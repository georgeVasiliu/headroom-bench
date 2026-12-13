#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

#define N 650
static int A[N][N];
static signed char x[N], bestx[N], curbx[N];
static long long y[N], del[N], Ecur;
static int tabu[N];
static long long bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd64()%(unsigned)n); }
static long long evalE(const signed char*v){
    long long s=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=v[i-1]; s+=t*t; } }
    return s;
}
static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1; d<=N; d++){ int k=N/d;
        for(int a=1;a<=k;a++)for(int b=1;b<=k;b++){ int mx=a>b?a:b; A[a*d-1][b*d-1]+= k-mx+1; } }
}
static void recompute(void){
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=(long long)A[i][j]*x[j]; y[i]=s; }
    Ecur=0; for(int i=0;i<N;i++){ del[i]=-4LL*x[i]*y[i]+4LL*A[i][i]; Ecur+=y[i]*x[i]; }
}
static inline void doflip(int i){
    Ecur+=del[i]; int xi=x[i]; const int*row=A[i];
    for(int j=0;j<N;j++) y[j]-=2LL*xi*row[j];
    x[i]=-xi;
    for(int j=0;j<N;j++) if(j!=i) del[j]+=8LL*xi*x[j]*row[j];
    del[i]=-4LL*x[i]*y[i]+4LL*A[i][i];
}
static void savebest(void){
    FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void tabu_run(long long iters, int tb){
    recompute(); for(int i=0;i<N;i++) tabu[i]=0;
    for(long long it=0; it<iters; it++){
        int bi=-1; long long bd=0;
        for(int j=0;j<N;j++){
            if(tabu[j]>it && !(Ecur+del[j]<bestE)) continue;
            if(bi<0||del[j]<bd){ bd=del[j]; bi=j; }
        }
        if(bi<0) for(int j=0;j<N;j++) if(bi<0||del[j]<bd){ bd=del[j]; bi=j; }
        doflip(bi); tabu[bi]=(int)(it+tb+rndn(tb));
        if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); }
    }
}
/* steepest descent until 1-flip local min, then 2-flip polish */
static void polish(void){
    for(;;){
        int bi=-1; long long bd=0;
        for(int j=0;j<N;j++) if(del[j]<bd){ bd=del[j]; bi=j; }
        if(bi<0) break;
        doflip(bi);
        if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); }
    }
    for(;;){
        int bi=-1,bj=-1; long long bd=0;
        for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
            long long d = del[i]+del[j]+8LL*A[i][j]*x[i]*x[j];
            if(d<bd){ bd=d; bi=i; bj=j; }
        }
        if(bi<0) break;
        doflip(bi); doflip(bj);
        for(;;){ int k=-1; long long b=0; for(int j=0;j<N;j++) if(del[j]<b){b=del[j];k=j;} if(k<0)break; doflip(k); }
        if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,N); savebest(); }
    }
}

int main(int argc,char**argv){
    int rounds = argc>1?atoi(argv[1]):200;
    long long iters = argc>2?atoll(argv[2]):150000;
    int kickmax = argc>3?atoi(argv[3]):40;
    if(argc>4) rs^=(unsigned long long)strtoull(argv[4],0,10)*0x9E3779B97F4A7C15ULL;
    buildA();
    // load seed
    FILE*f=fopen("best.txt","r");
    if(!f){ printf("no seed\n"); return 1; }
    int c,k=0; while((c=fgetc(f))!=EOF && k<N){ if(c=='+'||c=='-'){ bestx[k++]= (c=='+')?1:-1; } }
    fclose(f);
    if(k!=N){ printf("bad seed %d\n",k); return 1; }
    bestE = evalE(bestx);
    printf("seed E=%lld\n",bestE);
    for(int r=0;r<rounds;r++){
        if(r%7==6){ for(int i=0;i<N;i++) x[i]=(rnd64()&1)?1:-1; }
        else{
            memcpy(x,bestx,N);
            int fl=1+rndn(kickmax);
            for(int t=0;t<fl;t++) x[rndn(N)]*=-1;
        }
        tabu_run(iters, 6+rndn(10));
        polish();
        if((r%10)==0){ printf("r=%d best=%lld\n",r,bestE); fflush(stdout); }
    }
    printf("FINAL best=%lld direct=%lld\n",bestE,evalE(bestx));
    return 0;
}

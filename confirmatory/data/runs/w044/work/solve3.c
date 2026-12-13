#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N+1][N+1];
static int x[N+1], xb[N+1], xsav[N+1];
static long long g[N+1], gsav[N+1];
static long long Ecur, Esav;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
static int order[N+1];
static long long gain[N+1];
static void buildA(void){
    for(int d=1;d<=N;d++){ int M=N/d;
        for(int a=1;a<=M;a++){ int ia=d*a;
            for(int b=1;b<=M;b++){ int mx=a>b?a:b; A[ia][d*b]+=M-mx+1; } } }
}
static inline void recalcgain(void){ for(int i=1;i<=N;i++) gain[i]=-4LL*x[i]*g[i]+4LL*A[i][i]; }
static void computeGE(void){
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)A[i][j]*x[j]; g[i]=s; }
    long long E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i]; Ecur=E; recalcgain();
}
static inline void flip(int i){
    int xi=x[i];
    for(int j=1;j<=N;j++) g[j]-=2LL*A[i][j]*xi;
    x[i]=-xi;
    recalcgain();
    long long E=0; for(int j=1;j<=N;j++) E+=(long long)x[j]*g[j]; Ecur=E;
}
static void shuffleorder(void){ for(int i=1;i<=N;i++) order[i]=i;
    for(int i=N;i>1;i--){ int k=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[k];order[k]=t; } }
static int pass1(void){
    int any=0;
    for(;;){ int imp=0; shuffleorder();
        for(int t=1;t<=N;t++){ int i=order[t]; if(gain[i]<0){ flip(i); imp=1; any=1; } }
        if(!imp) break; }
    return any;
}
static int pass2(void){
    int any=0;
    for(int rep=0;rep<50;rep++){
        int besti=0,bestj=0; long long bg=0;
        for(int i=1;i<=N;i++){ long long gi=gain[i];
            for(int j=i+1;j<=N;j++){
                long long d=gi+gain[j]+8LL*A[i][j]*x[i]*x[j];
                if(d<bg){ bg=d; besti=i; bestj=j; }
            } }
        if(!besti) break;
        flip(besti); flip(bestj); any=1;
        pass1();
    }
    return any;
}
static void descend(void){ for(;;){ pass1(); if(!pass2()) break; } }
static void save(const char* fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]==1?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    rs^=(unsigned long long)(argc>2?atoi(argv[2]):1)*2654435761ULL+1234567ULL;
    buildA();
    clock_t t0=clock();
    long long best=1LL<<62; long long it=0,acc=0;
    int kick=argc>3?atoi(argv[3]):6; long long thr=argc>4?atoll(argv[4]):0;
    while(1){
        // random start
        for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
        computeGE(); descend();
        long long loc=Ecur;
        // ILS around this local optimum
        for(int round=0; round<40; round++){
            memcpy(xsav,x,sizeof(x)); memcpy(gsav,g,sizeof(g)); Esav=Ecur;
            int k=1+(int)(rnd()%(unsigned)kick);
            for(int t=0;t<k;t++){ int i=1+(int)(rnd()%(unsigned)N); flip(i); }
            descend();
            if(Ecur<best){ best=Ecur; memcpy(xb,x,sizeof(x)); save("best2.txt"); }
            if(Ecur<=Esav+thr){ acc++; }
            else { memcpy(x,xsav,sizeof(x)); memcpy(g,gsav,sizeof(g)); Ecur=Esav; recalcgain(); }
            if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        }
        it++;
        if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    }
    printf("starts=%lld acc=%lld best=%lld\n",it,acc,best);
    return 0;
}

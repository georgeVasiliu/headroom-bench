#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int A[N+1][N+1];
static int x[N+1];
static long long g[N+1];
static long long Ecur;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static int order[N+1];

static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){
        int M=N/d;
        for(int a=1;a<=M;a++){
            int ia=d*a;
            for(int b=1;b<=M;b++){
                int mx = a>b?a:b;
                A[ia][d*b] += M-mx+1;
            }
        }
    }
}
static void initx(void){
    for(int i=1;i<=N;i++) x[i]= (rnd()&1)?1:-1;
}
static void computeGE(void){
    for(int i=1;i<=N;i++){
        long long s=0;
        for(int j=1;j<=N;j++) s+= (long long)A[i][j]*x[j];
        g[i]=s;
    }
    long long E=0;
    for(int i=1;i<=N;i++) E+= (long long)x[i]*g[i];
    Ecur=E;
}
static inline long long dE(int i){ return -4LL*x[i]*g[i] + 4LL*A[i][i]; }
static inline void flip(int i){
    int xi=x[i];
    for(int j=1;j<=N;j++) g[j] -= 2LL*A[i][j]*xi;
    x[i]=-xi;
}
// full greedy descent
static void descend(void){
    for(;;){
        int improved=0;
        for(int i=1;i<=N;i++) order[i]=i;
        for(int i=N;i>1;i--){ int k=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[k];order[k]=t; }
        for(int t=1;t<=N;t++){
            int i=order[t];
            long long d=dE(i);
            if(d<0){ flip(i); Ecur+=d; improved=1; }
        }
        if(!improved) break;
    }
}
static void save(const char* fn){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 10.0;
    rs ^= (unsigned long long)(argc>2? atoi(argv[2]):12345)*2654435761ULL + 1234567ULL;
    buildA();
    clock_t t0=clock();
    long long best=1LL<<62; 
    long long iters=0;
    int xbest[N+1];
    while(1){
        initx(); computeGE();
        descend();
        if(Ecur<best){ best=Ecur; memcpy(xbest,x,sizeof(x)); save("best.txt"); }
        iters++;
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlim) break;
    }
    printf("restarts=%lld best=%lld\n",iters,best);
    memcpy(x,xbest,sizeof(x));
    save("best.txt");
    return 0;
}

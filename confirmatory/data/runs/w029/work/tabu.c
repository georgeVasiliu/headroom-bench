#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int C[N+1][N+1];
static int x[N+1];
static int g[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static clock_t t0;
static double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){ int L=N/d;
        for(int a=0;a<L;a++) for(int b=a;b<L;b++){ int v=L-b;
            C[(a+1)*d][(b+1)*d]+=v; if(a!=b) C[(b+1)*d][(a+1)*d]+=v; } }
}
static long long computeE(void){
    long long e=0;
    for(int i=1;i<=N;i++){ int s=0; const int*ci=C[i]; for(int j=1;j<=N;j++) s+=ci[j]*x[j]; g[i]=s; e+=(long long)x[i]*s; }
    return e;
}
static inline long long delta1(int k){ return -4LL*(long long)x[k]*((long long)g[k]-(long long)C[k][k]*x[k]); }
static inline void applyflip(int k){ int s=-2*x[k]; E+=delta1(k); x[k]=-x[k]; const int*ck=C[k]; for(int j=1;j<=N;j++) g[j]+=ck[j]*s; }
static void writebest(void){ FILE*f=fopen("/work/best.txt","w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void loadseed(const char*fn){ FILE*f=fopen(fn,"r"); if(!f) return; int i=1,c; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} } fclose(f); }

int main(int argc,char**argv){
    double tlimit=argc>1?atof(argv[1]):10.0;
    rs=argc>2?strtoull(argv[2],0,10):99ULL; if(!rs)rs=1;
    int tenureBase=argc>3?atoi(argv[3]):10;
    buildC(); t0=clock(); bestE=(long long)1<<62;
    loadseed("/work/best.txt");
    E=computeE(); bestE=E; memcpy(bestx,x,sizeof(x));
    fprintf(stderr,"start %lld\n",E);
    int tabu[N+1]; memset(tabu,0,sizeof(tabu));
    long long it=0;
    long long localbest=E;
    while(el()<tlimit){
        it++;
        long long bd=(long long)1<<62; int bk=-1;
        for(int k=1;k<=N;k++){
            long long d=delta1(k);
            if(tabu[k]>it && !(E+d<bestE)) continue;
            if(d<bd){ bd=d; bk=k; }
        }
        if(bk<0){ memset(tabu,0,sizeof(tabu)); continue; }
        applyflip(bk);
        tabu[bk]=it+tenureBase+rndint(tenureBase);
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); writebest(); }
        if(E<localbest) localbest=E;
        /* restart when stuck for long */
        if(it%200000==0){
            if(localbest>bestE+ (long long)(0.02*bestE)){
                memcpy(x,bestx,sizeof(x)); E=computeE(); localbest=E; memset(tabu,0,sizeof(tabu));
                int q=2+rndint(10); for(int t=0;t<q;t++) applyflip(1+rndint(N));
            }
        }
    }
    writebest();
    printf("best %lld it %lld\n",bestE,it);
    return 0;
}

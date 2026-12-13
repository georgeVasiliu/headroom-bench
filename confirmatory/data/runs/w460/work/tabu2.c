#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int kd[N+1];
static int x[N+1];
static long long g[N+1];
static int Aii[N+1];
static int ndiv[N+1];
static int divs[N+1][32];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){ int a=0;
        for(int q=0;q<ndiv[i];q++){ int d=divs[i][q]; a += kd[d]-i/d+1; }
        Aii[i]=a; }
}
static void calcg(void){
    for(int i=1;i<=N;i++) g[i]=0;
    static long long Ss[N+2],T[N+2];
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; Ss[m]=s; }
        T[k+1]=0; for(int m=k;m>=1;m--) T[m]=T[m+1]+Ss[m];
        for(int m=1;m<=k;m++) g[m*d]+=T[m];
    }
}
static long long calcE(void){
    long long e=0;
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; e+=(long long)s*s; } }
    return e;
}
static inline void flip(int i){
    int dl=-2*x[i];
    x[i]=-x[i];
    for(int q=0;q<ndiv[i];q++){
        int d=divs[i][q], k=kd[d], mi=i/d;
        int c1=k-mi+1;
        for(int j=d;j<=i;j+=d) g[j]+= (long long)dl*c1;
        for(int mj=mi+1;mj<=k;mj++) g[mj*d]+= (long long)dl*(k-mj+1);
    }
}
static void writex(const char*fn,const int*v){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(v[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void readx(const char*fn,int*v){
    FILE*f=fopen(fn,"r"); int i=1,c;
    if(!f) return;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){v[i++]=1;} else if(c=='-'){v[i++]=-1;} }
    fclose(f);
}

int main(int argc,char**argv){
    setup();
    double tlimit = argc>1? atof(argv[1]) : 10;
    int tb = argc>2? atoi(argv[2]) : 8;
    int tr = argc>3? atoi(argv[3]) : 10;
    const char*out = argc>4? argv[4] : "tabu.txt";
    rs ^= (unsigned long long)(argc>5?atoll(argv[5]):7)*2654435761ULL+99;
    const char*init = argc>6? argv[6] : "";
    long long stage = argc>7? atoll(argv[7]) : 30000;   /* iters without improvement before perturb */

    static long long tabu[N+1];
    int bestx[N+1]; long long bestE=(long long)4e18;
    int cur[N+1];
    if(init[0]){ for(int i=1;i<=N;i++) cur[i]=1; readx(init,cur); }
    else for(int i=1;i<=N;i++) cur[i]=(rnd()&1)?1:-1;
    memcpy(x,cur,sizeof(x));
    calcg(); long long E=calcE();
    memcpy(bestx,x,sizeof(x)); bestE=E; writex(out,bestx);
    clock_t t0=clock();
    long long iter=0;
    for(int i=1;i<=N;i++) tabu[i]=0;
    long long lastImprove=0;
    int kicks=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iter++;
        int bi=-1; long long bd=0;
        for(int i=1;i<=N;i++){
            long long dE = -4LL*x[i]*g[i] + 4LL*Aii[i];
            if(tabu[i]>iter && !(E+dE<bestE)) continue;
            if(bi<0 || dE<bd){ bi=i; bd=dE; }
        }
        if(bi<0){ for(int i=1;i<=N;i++) tabu[i]=0; continue; }
        flip(bi); E+=bd;
        tabu[bi]=iter+tb+ (long long)(rnd()%tr);
        if(E<bestE){
            bestE=E; memcpy(bestx,x,sizeof(x)); writex(out,bestx);
            fprintf(stderr,"it=%lld E=%lld\n",iter,bestE);
            lastImprove=iter;
        }
        if(iter-lastImprove>stage){
            /* perturb from best */
            kicks++;
            memcpy(x,bestx,sizeof(x));
            int np = 8 + (int)(rnd()%(N/6));
            for(int q=0;q<np;q++){ int i=1+(int)(rnd()%N); x[i]=-x[i]; }
            calcg(); E=calcE();
            for(int i=1;i<=N;i++) tabu[i]=0;
            lastImprove=iter;
        }
    }
    printf("BEST %lld kicks=%d\n",bestE,kicks);
    return 0;
}

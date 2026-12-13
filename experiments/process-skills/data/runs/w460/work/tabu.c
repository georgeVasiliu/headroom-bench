#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int kd[N+1];
static int x[N+1];
static long long g[N+1];    /* g = A x */
static int Aii[N+1];
static int ndiv[N+1];
static int divs[N+1][32];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){
        int a=0;
        for(int q=0;q<ndiv[i];q++){ int d=divs[i][q]; a += kd[d]-i/d+1; }
        Aii[i]=a;
    }
}
/* recompute g = A x from scratch */
static void calcg(void){
    for(int i=1;i<=N;i++) g[i]=0;
    for(int d=1;d<=N;d++){
        int k=kd[d];
        long long S=0; /* suffix sums */
        /* T(m) = sum_{m'>=m} S(d,m'); do it in two passes */
        static long long Ss[N+1], T[N+1];
        int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; Ss[m]=s; }
        T[k+1]=0;
        for(int m=k;m>=1;m--) T[m]=T[m+1]+Ss[m];
        for(int m=1;m<=k;m++) g[m*d]+=T[m];
        (void)S;
    }
}
static long long calcE(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; e+=(long long)s*s; }
    }
    return e;
}
static inline void flip(int i){
    int dl=-2*x[i];
    x[i]=-x[i];
    /* g_j += dl * A_{ji} */
    for(int q=0;q<ndiv[i];q++){
        int d=divs[i][q], k=kd[d], mi=i/d;
        int c1=k-mi+1;
        int j;
        for(j=d;j<=i;j+=d) g[j]+= (long long)dl*c1;
        for(int mj=mi+1;mj<=k;mj++) g[mj*d]+= (long long)dl*(k-mj+1);
    }
}
static void writex(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void readx(const char*fn){
    FILE*f=fopen(fn,"r"); int i=1,c;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
    fclose(f);
}

int main(int argc,char**argv){
    setup();
    double tlimit = argc>1? atof(argv[1]) : 10;
    int tenure_base = argc>2? atoi(argv[2]) : 8;
    int tenure_rand = argc>3? atoi(argv[3]) : 10;
    const char*out = argc>4? argv[4] : "tabu.txt";
    rs ^= (unsigned long long)(argc>5?atoll(argv[5]):7)*2654435761ULL+99;
    const char*init = argc>6? argv[6] : "";

    long long bestE = (long long)4e18; int bestx[N+1];
    static long long tabu[N+1];
    clock_t t0=clock();
    long long iter=0;
    int restart=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        restart++;
        if(init[0] && restart==1) readx(init);
        else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
        calcg();
        long long E=calcE();
        for(int i=1;i<=N;i++) tabu[i]=0;
        long long localBest=E; int localBestx[N+1]; memcpy(localBestx+1,x+1,sizeof(int)*N);
        long long stagelimit = 20000 + 200*N;
        long long lastImprove=iter;
        while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
            iter++;
            int bi=-1; long long bd=0; long long bE=0;
            for(int i=1;i<=N;i++){
                long long dE = -4LL*x[i]*g[i] + 4LL*Aii[i];
                if(tabu[i]>iter && !(E+dE<localBest)) continue;
                if(bi<0 || dE<bd){ bi=i; bd=dE; bE=E+dE; }
            }
            if(bi<0){ /* all tabu: clear */
                for(int i=1;i<=N;i++) tabu[i]=0; continue;
            }
            flip(bi); E=bE;
            tabu[bi]=iter+tenure_base+ (long long)(rnd()%tenure_rand);
            if(E<localBest){ localBest=E; memcpy(localBestx+1,x+1,sizeof(int)*N); lastImprove=iter; }
            if(iter-lastImprove > stagelimit) break;
        }
        if(localBest<bestE){
            bestE=localBest; memcpy(bestx+1,localBestx+1,sizeof(int)*N);
            memcpy(x+1,localBestx+1,sizeof(int)*N); writex(out);
            fprintf(stderr,"r%d it=%lld E=%lld\n",restart,iter,bestE);
        }
    }
    printf("BEST %lld\n",bestE);
    return 0;
}

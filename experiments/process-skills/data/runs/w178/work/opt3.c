#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int C[N+1][N+1];
static int x[N+1];
static long long g[N+1];
static long long dl[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;

static unsigned long long rngstate;
static inline unsigned long long rnd(void){
    rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
    return rngstate;
}
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){
        int n = N/d;
        for(int a=1;a<=n;a++)
            for(int b=1;b<=n;b++){
                int m = a>b?a:b;
                C[a*d][b*d] += (n - m + 1);
            }
    }
}

static void recompute(void){
    for(int i=1;i<=N;i++){
        long long s=0; const int *Ci=C[i];
        for(int j=1;j<=N;j++) s += (long long)Ci[j]*x[j];
        g[i]=s;
    }
    long long e=0;
    for(int i=1;i<=N;i++) e += (long long)x[i]*g[i];
    E=e;
    for(int i=1;i<=N;i++) dl[i] = -4LL*x[i]*(g[i] - (long long)C[i][i]*x[i]);
}

static inline void flip(int i){
    E += dl[i];
    long long xi = x[i];
    const int *Ci = C[i];
    for(int j=1;j<=N;j++) g[j] -= 2*xi*(long long)Ci[j];
    x[i] = -x[i];
    for(int j=1;j<=N;j++) dl[j] = -4LL*x[j]*(g[j] - (long long)C[j][j]*x[j]);
}

static const char *OUTP="best.txt";
static void savebest(void){
    FILE*f=fopen(OUTP,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void checkbest(void){
    if(E < bestE){ bestE = E; memcpy(bestx,x,sizeof(x)); }
}

static void descend(void){
    for(;;){
        int bi=-1; long long bd=0;
        for(int i=1;i<=N;i++) if(dl[i]<bd){ bd=dl[i]; bi=i; }
        if(bi<0) break;
        flip(bi);
    }
    checkbest();
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345ULL;
    double tl = argc>2?atof(argv[2]):30.0;
    const char *out = argc>3?argv[3]:"best.txt"; OUTP=out;
    const char *initf = argc>4?argv[4]:"";
    int tenmin = argc>5?atoi(argv[5]):6;
    int tenrange = argc>6?atoi(argv[6]):10;
    rngstate = seed*2862933555777941757ULL + 3037000493ULL;
    if(!rngstate) rngstate=88172645463325252ULL;
    for(int k=0;k<20;k++) rnd();

    buildC();
    bestE = (long long)1<<62;
    int have=0;
    if(initf[0]){
        FILE*f=fopen(initf,"r");
        if(f){
            int n=0,ch;
            while((ch=fgetc(f))!=EOF && n<N){ if(ch=='+'){x[++n]=1;} else if(ch=='-'){x[++n]=-1;} }
            fclose(f);
            if(n==N){ recompute(); checkbest(); have=1; }
        }
    }
    if(!have){
        for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
        recompute(); checkbest();
    }

    int tabu[N+1]; memset(tabu,0,sizeof(tabu));
    clock_t t0=clock();
    long long it=0, lastimp=0;
    memcpy(x,bestx,sizeof(x)); recompute();
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tl) break;
        for(int inner=0; inner<2000; inner++){
            int bi=-1; long long bd=(long long)1<<62;
            for(int i=1;i<=N;i++){
                long long d=dl[i];
                if(d<bd && (tabu[i]<=it || E+d<bestE)){ bd=d; bi=i; }
            }
            if(bi<0){ for(int i=1;i<=N;i++) tabu[i]=0; continue; }
            flip(bi);
            tabu[bi] = (int)(it + tenmin + (int)(rnd()%(unsigned)tenrange));
            it++;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); lastimp=it; savebest(); }
        }
        if(it-lastimp > 20000){
            /* restart from best with perturbation */
            memcpy(x,bestx,sizeof(x)); recompute();
            int k = 2 + (int)(rnd()%(unsigned)(2+N/5));
            for(int t=0;t<k;t++) flip(1+(int)(rnd()%N));
            memset(tabu,0,sizeof(tabu));
            lastimp=it;
            if((rnd()%4)==0){
                for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
                recompute(); descend();
                memcpy(x,bestx,sizeof(x)); recompute();
            }
        }
    }
    checkbest();
    FILE*f=fopen(out,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
    printf("bestE %lld iters %lld\n",bestE,it);
    return 0;
}

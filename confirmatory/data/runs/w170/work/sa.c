#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int M[N+1][N+1];
static int Mii[N+1];
static signed char x[N+1];
static int g[N+1];
static long long E;

static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>11); }

static void build_M(void){
    memset(M,0,sizeof(M));
    for(int d=1;d<=N;d++){
        int L=N/d;
        for(int a=1;a<=L;a++)for(int b=a;b<=L;b++){
            int i=a*d,j=b*d;
            int v = (a==b)? (L-a+1) : (L-b+1);
            M[i][j]+=v;
            if(i!=j) M[j][i]+=v;
        }
    }
    for(int i=1;i<=N;i++) Mii[i]=M[i][i];
}

static void compute_g(void){
    for(int i=1;i<=N;i++){
        int s=0; const int *row=M[i];
        for(int j=1;j<=N;j++) s+=row[j]*x[j];
        g[i]=s;
    }
    long long e=0;
    for(int i=1;i<=N;i++) e+=(long long)x[i]*g[i];
    E=e;
}

static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

/* exact energy recompute directly to verify */
static long long energy_direct(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        long long t=0;
        for(int i=d;i<=N;i+=d){ t+=x[i]; e+=t*t; }
    }
    return e;
}

int main(int argc,char**argv){
    double secs = argc>1? atof(argv[1]) : 10.0;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345ULL;
    const char* out = argc>3? argv[3] : "best.txt";
    double T0 = argc>4? atof(argv[4]) : 400.0;
    double T1 = argc>5? atof(argv[5]) : 1.0;
    rs = seed*2654435761ULL+1; for(int i=0;i<10;i++) rnd();
    build_M();
    for(int i=1;i<=N;i++) x[i] = (rnd()&1)? 1:-1;
    compute_g();
    fprintf(stderr,"init E=%lld direct=%lld\n",E,energy_direct());
    long long bestE=E; static signed char bestx[N+1];
    memcpy(bestx,x,sizeof(x));
    save(out);
    clock_t c0=clock();
    long long iters=0, acc=0;
    double T=T0;
    /* exp lookup */
    static double exptab[4096];
    for(int i=0;i<4096;i++) exptab[i]=exp(-(double)i*16.0/4096.0);
    double temp=T0;
    long long chunk = 2000000;
    while(1){
        clock_t c=clock();
        if((double)(c-c0)/CLOCKS_PER_SEC>secs) break;
        for(long long k=0;k<chunk;k++){
            int i = 1 + (int)(rnd()%(unsigned)N);
            int xi=x[i];
            int delta = -4*xi*g[i] + 4*Mii[i];
            int acc_flag=0;
            if(delta<=0) acc_flag=1;
            else{
                double r = -delta/temp;
                if(r > -16.0){
                    int idx = (int)(-r*256.0);
                    if(idx<4096 && (double)(rnd()%1000000) < exptab[idx]*1000000.0) acc_flag=1;
                }
            }
            if(acc_flag){
                acc++;
                E+=delta;
                const int *row=M[i];
                int d2 = -2*xi;
                for(int j=1;j<=N;j++) g[j]+=d2*row[j];
                x[i]=-xi;
                if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out); }
            }
            iters++;
        }
        /* cooling */
        double frac = (double)(clock()-c0)/CLOCKS_PER_SEC/secs;
        if(frac>1) frac=1;
        temp = T0*pow(T1/T0,frac);
    }
    memcpy(x,bestx,sizeof(x));
    fprintf(stderr,"iters=%lld acc=%lld bestE=%lld direct=%lld check=%lld\n",iters,acc,bestE,energy_direct(),E);
    save(out);
    return 0;
}

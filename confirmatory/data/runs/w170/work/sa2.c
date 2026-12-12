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
            M[i][j]+=v; if(i!=j) M[j][i]+=v;
        }
    }
    for(int i=1;i<=N;i++) Mii[i]=M[i][i];
}
static void compute_g(void){
    for(int i=1;i<=N;i++){ int s=0; const int*row=M[i]; for(int j=1;j<=N;j++) s+=row[j]*x[j]; g[i]=s; }
    long long e=0; for(int i=1;i<=N;i++) e+=(long long)x[i]*g[i]; E=e;
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static double exptab[8192];
static inline int accept(int delta,double temp){
    if(delta<=0) return 1;
    if(temp<=1e-9) return 0;
    double r = -delta/temp;
    if(r <= -32.0) return 0;
    int idx=(int)(-r*256.0); if(idx>=8192) return 0;
    return (rnd()%1000000u) < (unsigned)(exptab[idx]*1000000.0);
}
int main(int argc,char**argv){
    double secs = argc>1? atof(argv[1]) : 10.0;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 1ULL;
    const char* out = argc>3? argv[3] : "best.txt";
    double T0 = argc>4? atof(argv[4]) : 1000.0;
    double T1 = argc>5? atof(argv[5]) : 0.5;
    int ncyc = argc>6? atoi(argv[6]) : 8;
    rs = seed*2654435761ULL+1; for(int i=0;i<20;i++) rnd();
    build_M();
    for(int i=0;i<8192;i++) exptab[i]=exp(-(double)i*32.0/8192.0);
    for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    compute_g();
    long long bestE=E; static signed char bestx[N+1]; memcpy(bestx,x,sizeof(x)); save(out);
    clock_t c0=clock();
    long long iters=0,acc=0;
    for(int cyc=0; cyc<ncyc; cyc++){
        double cstart=(double)(clock()-c0)/CLOCKS_PER_SEC;
        if(cstart>secs) break;
        double cend = secs*(double)(cyc+1)/ncyc;
        double temp=T0;
        long long it=0;
        while(1){
            clock_t c=clock(); double el=(double)(c-c0)/CLOCKS_PER_SEC;
            if(el>cend) break;
            if(el>secs) break;
            for(int k=0;k<200000;k++){
                int i=1+(int)(rnd()%(unsigned)N);
                int xi=x[i];
                int delta=-4*xi*g[i]+4*Mii[i];
                if(accept(delta,temp)){
                    acc++; E+=delta;
                    const int*row=M[i]; int d2=-2*xi;
                    for(int j=1;j<=N;j++) g[j]+=d2*row[j];
                    x[i]=-xi;
                    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out); }
                }
                iters++; it++;
            }
            double frac=(el-cstart)/(cend-cstart); if(frac>1)frac=1; if(frac<0)frac=0;
            temp=T0*pow(T1/T0,frac);
        }
        /* greedy descent */
        int improved=1;
        while(improved){
            improved=0;
            for(int i=1;i<=N;i++){
                int xi=x[i]; int delta=-4*xi*g[i]+4*Mii[i];
                if(delta<0){ E+=delta; const int*row=M[i]; int d2=-2*xi; for(int j=1;j<=N;j++) g[j]+=d2*row[j]; x[i]=-xi; improved=1;
                    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out); } }
            }
        }
        fprintf(stderr,"cycle %d bestE=%lld curE=%lld t=%.1f\n",cyc,bestE,E,(double)(clock()-c0)/CLOCKS_PER_SEC);
    }
    memcpy(x,bestx,sizeof(x));
    fprintf(stderr,"iters=%lld acc=%lld bestE=%lld\n",iters,acc,bestE);
    save(out);
    return 0;
}

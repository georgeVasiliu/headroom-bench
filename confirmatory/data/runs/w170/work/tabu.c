#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int M[N+1][N+1];
static int Mii[N+1];
static signed char x[N+1], bestx[N+1];
static int g[N+1], delta[N+1], tabu[N+1];
static long long E, bestE;
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>11); }
static void build_M(void){
    memset(M,0,sizeof(M));
    for(int d=1;d<=N;d++){ int L=N/d;
        for(int a=1;a<=L;a++)for(int b=a;b<=L;b++){
            int i=a*d,j=b*d; int v=(a==b)?(L-a+1):(L-b+1);
            M[i][j]+=v; if(i!=j) M[j][i]+=v;
        }}
    for(int i=1;i<=N;i++) Mii[i]=M[i][i];
}
static void compute_g(void){
    for(int i=1;i<=N;i++){ int s=0; const int*row=M[i]; for(int j=1;j<=N;j++) s+=row[j]*x[j]; g[i]=s; }
    E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i];
    for(int i=1;i<=N;i++) delta[i]=-4*x[i]*g[i]+4*Mii[i];
}
static inline void flip(int i){
    int xi=x[i]; E+=delta[i];
    const int*row=M[i]; int d2=-2*xi;
    for(int j=1;j<=N;j++) g[j]+=d2*row[j];
    x[i]=-xi;
    for(int j=1;j<=N;j++) delta[j]=-4*x[j]*g[j]+4*Mii[j];
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):10.0;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):1ULL;
    const char*out=argc>3?argv[3]:"btabu.txt";
    int tmin=argc>4?atoi(argv[4]):8;
    int tspan=argc>5?atoi(argv[5]):10;
    int restarts=argc>6?atoi(argv[6]):1;
    rs=seed*2654435761ULL+1; for(int i=0;i<20;i++) rnd();
    build_M();
    clock_t c0=clock();
    bestE=1LL<<60;
    for(int r=0;r<restarts;r++){
        for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
        compute_g();
        memset(tabu,0,sizeof(tabu));
        long long it=0;
        while(1){
            if((it&1023)==0){ double el=(double)(clock()-c0)/CLOCKS_PER_SEC; if(el>secs){ goto done; } }
            int bi=0,bv=0;
            for(int i=1;i<=N;i++){
                int d=delta[i];
                if(tabu[i]>it){ if(E+d<bestE && (bi==0||d<bv)){ bi=i; bv=d; } }
                else if(bi==0||d<bv){ bi=i; bv=d; }
            }
            if(!bi){ bi=1+(int)(rnd()%(unsigned)N); }
            flip(bi);
            tabu[bi]=it+tmin+(int)(rnd()%(unsigned)tspan);
            it++;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out);
                fprintf(stderr,"E=%lld it=%lld r=%d t=%.1f\n",bestE,it,r,(double)(clock()-c0)/CLOCKS_PER_SEC); }
        }
    }
    done:
    fprintf(stderr,"final best=%lld\n",bestE);
    return 0;
}

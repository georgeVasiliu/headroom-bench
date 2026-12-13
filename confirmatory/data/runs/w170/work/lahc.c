#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int M[N+1][N+1];
static int Mii[N+1];
static signed char x[N+1], bestx[N+1];
static int g[N+1];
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
}
static inline void flip(int i){
    int xi=x[i]; E += -4*xi*g[i]+4*Mii[i];
    const int*row=M[i]; int d2=-2*xi;
    for(int j=1;j<=N;j++) g[j]+=d2*row[j];
    x[i]=-xi;
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void load(const char*fn){
    FILE*f=fopen(fn,"r"); int c,k=0;
    while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} }
    fclose(f); if(k!=N){ fprintf(stderr,"load fail %d\n",k); exit(1);} }
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):10.0;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):1ULL;
    const char*out=argc>3?argv[3]:"blahc.txt";
    const char*in=argc>4?argv[4]:"";
    int Lh=argc>5?atoi(argv[5]):20000;
    rs=seed*2654435761ULL+1; for(int i=0;i<20;i++) rnd();
    build_M();
    if(in[0]) load(in); else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    compute_g();
    bestE=E; memcpy(bestx,x,sizeof(x)); save(out);
    static long long hist[4000000];
    if(Lh>4000000) Lh=4000000;
    for(int i=0;i<Lh;i++) hist[i]=E;
    clock_t c0=clock(); long long it=0, acc=0;
    while(1){
        if((it&65535)==0){ double el=(double)(clock()-c0)/CLOCKS_PER_SEC; if(el>secs) break; }
        int i=1+(int)(rnd()%(unsigned)N);
        int xi=x[i];
        int delta=-4*xi*g[i]+4*Mii[i];
        long long v=E+delta;
        int idx=(int)(it%(long long)Lh);
        if(delta<=0 || v<=hist[idx]){
            flip(i); acc++;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out); }
        }
        if(E<hist[idx]) hist[idx]=E;
        it++;
    }
    fprintf(stderr,"it=%lld acc=%lld best=%lld\n",it,acc,bestE);
    return 0;
}

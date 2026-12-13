#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int M[N+1][N+1];
static int Mii[N+1];
static signed char x[N+1], bestx[N+1], xsave[N+1];
static int g[N+1], gsave[N+1];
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
static inline void flip(int i){
    int xi=x[i]; E += -4*xi*g[i]+4*Mii[i];
    const int*row=M[i]; int d2=-2*xi;
    for(int j=1;j<=N;j++) g[j]+=d2*row[j];
    x[i]=-xi;
}
static void compute_g(void){
    for(int i=1;i<=N;i++){ int s=0; const int*row=M[i]; for(int j=1;j<=N;j++) s+=row[j]*x[j]; g[i]=s; }
    E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i];
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void load(const char*fn){
    FILE*f=fopen(fn,"r"); int c,k=0;
    while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} }
    fclose(f); if(k!=N){ fprintf(stderr,"load fail %d\n",k); exit(1);} }
static void descend(void){
    int improved=1;
    while(improved){ improved=0;
        for(int i=1;i<=N;i++){ int xi=x[i]; int delta=-4*xi*g[i]+4*Mii[i];
            if(delta<0){ flip(i); improved=1; } }
    }
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):10.0;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):1ULL;
    const char*out=argc>3?argv[3]:"b4.txt";
    const char*in=argc>4?argv[4]:"";
    double pinterval=argc>5?atof(argv[5]):0.5;
    rs=seed*2654435761ULL+1; for(int i=0;i<20;i++) rnd();
    build_M();
    if(in[0]) load(in); else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    compute_g(); descend();
    bestE=E; memcpy(bestx,x,sizeof(x)); save(out);
    fprintf(stderr,"start E=%lld\n",E);
    clock_t c0=clock(); long long tries=0, succ=0;
    double lastprint=0;
    while(1){
        double el=(double)(clock()-c0)/CLOCKS_PER_SEC; if(el>secs) break;
        memcpy(gsave,g,sizeof(g)); memcpy(xsave,x,sizeof(x)); long long Eold=E;
        if((double)(rnd()%1000)/1000.0 < pinterval){
            int a=1+(int)(rnd()%(unsigned)N);
            int len=1+(int)(rnd()%(unsigned)(N-a+1));
            /* bias toward small lengths sometimes */
            if((rnd()&1)) len=1+(int)(rnd()%((unsigned)(N-a+1)<20?(unsigned)(N-a+1):20));
            for(int i=a;i<a+len;i++) flip(i);
        } else {
            int k=1+(int)(rnd()%4u);
            for(int t=0;t<k;t++){ int i=1+(int)(rnd()%(unsigned)N); flip(i); }
        }
        descend(); tries++;
        if(E<Eold){ if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out); succ++;
            if(el-lastprint>0.5){ fprintf(stderr,"E=%lld t=%.1f tries=%lld\n",bestE,el,tries); lastprint=el; } } }
        else { memcpy(g,gsave,sizeof(g)); memcpy(x,xsave,sizeof(x)); E=Eold; }
    }
    fprintf(stderr,"final best=%lld tries=%lld succ=%lld\n",bestE,tries,succ);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int C[N][N];
static int x[N], g[N];
static int bestx[N];
long long E, bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
    static int divs[N+1][32]; static int nd[N+1];
    for(int m=1;m<=N;m++) nd[m]=0; for(int d=1;d<=N;d++) for(int m=d;m<=N;m+=d) divs[m][nd[m]++]=d;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        int a=i+1,b=j+1; int ga=a,gb=b;
        while(gb){int t=ga%gb;ga=gb;gb=t;}
        int s=0;
        for(int k=0;k<nd[ga];k++){int d=divs[ga][k]; s+= N/d - (a>b?a:b)/d + 1;}
        C[i][j]=s;
    }
}
static void recompute(void){
    E=0;
    for(int i=0;i<N;i++){ g[i]=0; for(int j=0;j<N;j++) g[i]+=x[j]*C[j][i]; }
    for(int i=0;i<N;i++) E += (long long)x[i]*g[i];
}
int main(int argc,char**argv){
    int iters=atoi(argv[1]); double T0=atof(argv[2]), T1=atof(argv[3]); rs=atoll(argv[4])*2654435761ULL+12345; if(!rs)rs=88172645463325252ULL;
    const char*out=argv[5];
    buildC();
    for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1;
    recompute(); bestE=E; memcpy(bestx,x,sizeof x);
    double cool=pow(T1/T0,1.0/iters);
    double T=T0;
    for(int it=0;it<iters;it++){
        int j=(int)(rnd()%(unsigned)N);
        int cjj=C[j][j];
        int dE = -4*x[j]*g[j] + 4*cjj;
        if(dE<=0 || urand()<exp(-dE/T)){
            int k=-2*x[j]; x[j]=-x[j];
            const int*row=C[j];
            for(int i=0;i<N;i++) g[i]+=k*row[i];
            E+=dE;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); }
        }
        T*=cool;
    }
    FILE*f=fopen(out,"w");
    for(int i=0;i<N;i++) fputc(bestx[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
    printf("bestE %lld\n",bestE);
    return 0;
}

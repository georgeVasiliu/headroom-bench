#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int C[N][N];
static int x[N], g[N], bestx[N];
long long E, bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void buildC(void){
    static int divs[N+1][32]; static int nd[N+1];
    for(int m=1;m<=N;m++) nd[m]=0;
    for(int d=1;d<=N;d++) for(int m=d;m<=N;m+=d) divs[m][nd[m]++]=d;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){
        int a=i+1,b=j+1,ga=a,gb=b;
        while(gb){int t=ga%gb;ga=gb;gb=t;}
        int s=0;
        for(int k=0;k<nd[ga];k++){int d=divs[ga][k]; s+= N/d - (a>b?a:b)/d + 1;}
        C[i][j]=s;
    }
}
static void recompute(void){
    E=0;
    for(int i=0;i<N;i++){ int s=0; for(int j=0;j<N;j++) s+=x[j]*C[j][i]; g[i]=s; }
    for(int i=0;i<N;i++) E += (long long)x[i]*g[i];
}
static void save(void){
    FILE*f=fopen("/work/twobest.txt","w"); for(int i=0;i<N;i++) fputc(bestx[i]==1?'+':'-',f); fputc('\n',f); fclose(f);
}
static void load(const char*in){
    FILE*f=fopen(in,"r"); int k=0,c;
    while((c=fgetc(f))!=EOF) if(c=='+'||c=='-'){ if(k<N) x[k++]=(c=='+')?1:-1; }
    fclose(f); if(k!=N){fprintf(stderr,"bad load\n");exit(1);} }
static inline void flip1(int j){ int k=-2*x[j]; x[j]=-x[j]; const int*row=C[j];
    for(int i=0;i<N;i++) g[i]+=k*row[i]; }
static void descend1(void){
    for(;;){ int bj=-1,bd=0;
        for(int j=0;j<N;j++){ int dE=-4*x[j]*g[j]+4*C[j][j]; if(dE<bd){bd=dE;bj=j;} }
        if(bj<0) return;
        flip1(bj); E+=bd; }
}
int main(int argc,char**argv){
    long long rounds=atoll(argv[1]); int kickmax=atoi(argv[2]);
    rs=atoll(argv[3])*2654435761ULL+12345; if(!rs)rs=1;
    buildC(); load(argv[4]); recompute(); descend1();
    bestE=E; memcpy(bestx,x,sizeof x); save();
    printf("init after 1opt %lld\n",bestE); fflush(stdout);
    for(long long r=0;r<rounds;r++){
        memcpy(x,bestx,sizeof x); recompute();
        int k=1+(int)(rnd()%(unsigned)kickmax);
        for(int i=0;i<k;i++) flip1((int)(rnd()%(unsigned)N));
        recompute(); descend1();
        for(;;){
            int bj=-1,bk=-1,bd=0;
            for(int j=0;j<N;j++){ int xj=x[j], gj=g[j], dj=4*C[j][j]-4*xj*gj;
                const int*row=C[j];
                for(int t=j+1;t<N;t++){ int d=dj + 4*C[t][t]-4*x[t]*g[t] + 8*xj*x[t]*row[t];
                    if(d<bd){bd=d;bj=j;bk=t;} } }
            if(bj<0) break;
            int d=bd; int kj=-2*x[bj], kk=-2*x[bk]; x[bj]=-x[bj]; x[bk]=-x[bk];
            const int*ra=C[bj]; const int*rb=C[bk];
            for(int i=0;i<N;i++) g[i]+=kj*ra[i]+kk*rb[i];
            E+=d; descend1();
        }
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); save(); printf("r%lld E %lld\n",r,bestE); fflush(stdout); }
    }
    printf("final %lld\n",bestE);
    return 0;
}

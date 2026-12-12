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
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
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
static void descend(void){
    for(;;){
        int bj=-1,bd=0;
        for(int j=0;j<N;j++){ int dE=-4*x[j]*g[j]+4*C[j][j]; if(dE<bd){bd=dE;bj=j;} }
        if(bj<0) return;
        int k=-2*x[bj]; x[bj]=-x[bj];
        const int*row=C[bj];
        for(int i=0;i<N;i++) g[i]+=k*row[i];
        E+=bd;
    }
}
static void save(const char*out){
    FILE*f=fopen(out,"w"); for(int i=0;i<N;i++) fputc(bestx[i]==1?'+':'-',f); fputc('\n',f); fclose(f);
}
static void load(const char*in){
    FILE*f=fopen(in,"r"); int k=0; int c;
    while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(k<N) x[k++] = (c=='+')?1:-1; } }
    fclose(f);
    if(k!=N){ fprintf(stderr,"bad load %d\n",k); exit(1);}    
}
int main(int argc,char**argv){
    int iters=atoi(argv[1]); double T0=atof(argv[2]), T1=atof(argv[3]);
    int restarts=atoi(argv[4]); rs=atoll(argv[5])*2654435761ULL+12345; if(!rs)rs=88172645463325252ULL;
    const char*out=argv[6]; const char*in=argv[7];
    buildC();
    bestE=1LL<<60;
    if(strcmp(in,"-")!=0){ load(in); recompute(); bestE=E; memcpy(bestx,x,sizeof x); printf("init %lld\n",bestE); }
    for(int r=0;r<restarts;r++){
        if(r==0 && strcmp(in,"-")!=0){ /* keep loaded */ }
        else { for(int i=0;i<N;i++) x[i]= (rnd()&1)?1:-1; recompute(); }
        double cool=pow(T1/T0,1.0/iters), T=T0;
        for(int it=0;it<iters;it++){
            int j=(int)(rnd()%(unsigned)N);
            int dE = -4*x[j]*g[j] + 4*C[j][j];
            if(dE<=0 || urand()<exp(-dE/T)){
                int k=-2*x[j]; x[j]=-x[j];
                const int*row=C[j];
                for(int i=0;i<N;i++) g[i]+=k*row[i];
                E+=dE;
            }
            T*=cool;
        }
        descend();
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); save(out); printf("r%d bestE %lld\n",r,bestE); fflush(stdout); }
    }
    printf("final bestE %lld\n",bestE);
    return 0;
}

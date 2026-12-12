#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int C[N][N];
static int x[N], g[N], bestx[N];
static int tabu[N];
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
static void save(const char*out){
    FILE*f=fopen(out,"w"); for(int i=0;i<N;i++) fputc(bestx[i]==1?'+':'-',f); fputc('\n',f); fclose(f);
}
static void load(const char*in){
    FILE*f=fopen(in,"r"); int k=0,c;
    while((c=fgetc(f))!=EOF) if(c=='+'||c=='-'){ if(k<N) x[k++]=(c=='+')?1:-1; }
    fclose(f); if(k!=N){fprintf(stderr,"bad load\n");exit(1);} }
static inline int dEof(int j){ return -4*x[j]*g[j] + 4*C[j][j]; }
static void flip(int j){ int k=-2*x[j]; x[j]=-x[j]; const int*row=C[j];
    for(int i=0;i<N;i++) g[i]+=k*row[i]; }
int main(int argc,char**argv){
    long long maxiter=atoll(argv[1]); int tmin=atoi(argv[2]), tmax=atoi(argv[3]);
    long long stall=atoll(argv[4]); int kick=atoi(argv[5]);
    rs=atoll(argv[6])*2654435761ULL+12345; if(!rs)rs=88172645463325252ULL;
    const char*out=argv[7]; const char*in=argv[8];
    buildC();
    load(in); recompute(); bestE=E; memcpy(bestx,x,sizeof x); save(out);
    printf("init %lld\n",bestE);
    memset(tabu,0,sizeof tabu);
    long long lastimp=0;
    for(long long it=1; it<=maxiter; it++){
        int bj=-1, bd=0;
        for(int j=0;j<N;j++){
            int d=dEof(j);
            if(tabu[j]>it && !(E+d<bestE)) continue;
            if(d<bd){ bd=d; bj=j; }
        }
        if(bj<0){ /* all tabu: pick any */ bj=(int)(rnd()%(unsigned)N); bd=dEof(bj); }
        flip(bj); E+=bd; tabu[bj]=it+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1));
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof x); save(out); lastimp=it;
            printf("it %lld E %lld\n",it,bestE); fflush(stdout); }
        if(it-lastimp>stall){
            memcpy(x,bestx,sizeof x); recompute();
            for(int k=0;k<kick;k++){ int j=(int)(rnd()%(unsigned)N); flip(j); }
            recompute(); memset(tabu,0,sizeof tabu); lastimp=it;
        }
    }
    printf("final %lld\n",bestE);
    return 0;
}

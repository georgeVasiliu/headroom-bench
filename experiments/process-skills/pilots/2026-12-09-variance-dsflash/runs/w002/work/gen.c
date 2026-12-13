#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#define N 650
static int C[N][N];
static int x[N];
static long long h[N];
static long long E;
static int bestx[N]; static long long bestE;
static unsigned long long rs=987654321987654321ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long fullE(void){
    long long tot=0;
    for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i-1]; tot+=t*t;} }
    return tot;
}
static void buildH(void){
    for(int n=0;n<N;n++){ long long s=0; for(int m=0;m<N;m++) s+=(long long)C[n][m]*x[m]; h[n]=s; }
    E=0; for(int n=0;n<N;n++) E+=(long long)x[n]*h[n];
}
static void save(void){
    FILE*fp=fopen("solution.txt","w");
    for(int n=0;n<N;n++) fputc(bestx[n]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):30.0;
    const char*initf = argc>2?argv[2]:"none";
    for(int d=1;d<=N;d++){
        int M=N/d;
        for(int i=1;i<=M;i++) for(int j=1;j<=M;j++) C[d*i-1][d*j-1] += M - (i>j?i:j) + 1;
    }
    /* init */
    char buf[4000]; int got=0;
    FILE*fp=fopen(initf,"r");
    if(fp){ size_t n=fread(buf,1,sizeof(buf)-1,fp); buf[n]=0; fclose(fp);
        int k=0; for(size_t i=0;i<n;i++){ if(buf[i]=='+'){ if(k<N) x[k++]=1; } else if(buf[i]=='-'){ if(k<N) x[k++]=-1; } }
        got = (k==N);
    }
    if(!got) for(int n=0;n<N;n++) x[n]=(rnd()&1)?1:-1;
    buildH();
    printf("init E(quad)=%lld fullE=%lld\n",E,fullE());
    for(int n=0;n<N;n++) bestx[n]=x[n];
    bestE=E;
    clock_t t0=clock();
    int restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        restarts++;
        if(restarts>1){
            if(rnd()%3){
                for(int n=0;n<N;n++) x[n]=bestx[n];
                int k=1+rnd()%60;
                for(int t=0;t<k;t++) x[rnd()%N]*=-1;
            } else {
                for(int n=0;n<N;n++) x[n]=(rnd()&1)?1:-1;
            }
            buildH();
        }
        double T=120.0, cool=0.99995;
        int moves=300000;
        for(int t=0;t<moves;t++){
            int n=rnd()%N;
            long long d = -4LL*x[n]*h[n] + 4LL*C[n][n];
            if(d<=0 || rndd()<exp(-(double)d/T)){
                int old=x[n];
                for(int m=0;m<N;m++) h[m]-=2LL*C[m][n]*old;
                x[n]=-old; E+=d;
                if(E<bestE){ bestE=E; for(int q=0;q<N;q++) bestx[q]=x[q]; save(); }
            }
            T*=cool; if(T<0.02) T=0.02;
        }
        /* greedy descent on best */
        for(int n=0;n<N;n++) x[n]=bestx[n];
        buildH();
        int improved=1;
        while(improved){
            improved=0;
            for(int n=0;n<N;n++){
                long long d = -4LL*x[n]*h[n] + 4LL*C[n][n];
                if(d<0){ int old=x[n]; for(int m=0;m<N;m++) h[m]-=2LL*C[m][n]*old; x[n]=-old; E+=d; improved=1; }
            }
        }
        if(E<bestE){ bestE=E; for(int q=0;q<N;q++) bestx[q]=x[q]; save(); }
    }
    for(int n=0;n<N;n++) x[n]=bestx[n];
    long long fe=fullE();
    printf("best quad=%lld full=%lld restarts=%d\n",bestE,fe,restarts);
    save();
    return 0;
}

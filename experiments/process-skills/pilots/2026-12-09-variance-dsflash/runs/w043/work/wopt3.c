#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 700
static int N;
static int x[MAXN+1], bestx[MAXN+1];
static int W[MAXN+1][MAXN+1];
static long long g[MAXN+1];
static long long E, bestE;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static void buildW(void){
    memset(W,0,sizeof(W));
    for(int d=1;d<=N;d++){ int c=N/d+1;
        for(int a=d;a<=N;a+=d) for(int b=d;b<=N;b+=d){ int m=a>b?a:b; W[a][b]+= c - m/d; }
    }
}
static void computeE(void){ E=0;
    for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=(long long)W[i][j]*x[j]; g[i]=s; E+=x[i]*s; } }
static inline long long d1(int p){ return -4LL*x[p]*g[p] + 4LL*W[p][p]; }
static inline void flip(int p){ long long v=x[p]; E+=d1(p); x[p]=-v; for(int j=1;j<=N;j++) g[j]-=2*v*(long long)W[p][j]; }
static void saveBest(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

static void descend1(void){ int im=1; while(im){ im=0; for(int p=1;p<=N;p++) if(d1(p)<0){ flip(p); im=1; } } }
static void descend2(void){
    for(;;){ long long bd=0; int bp=0,bq=0;
        for(int p=1;p<=N;p++){ long long dp=d1(p); int xp=x[p];
            for(int q=p+1;q<=N;q++){ long long d=dp+d1(q)+8LL*W[p][q]*xp*x[q]; if(d<bd){bd=d;bp=p;bq=q;} } }
        if(bd<0){ flip(bp); flip(bq); descend1(); } else break; }
}
static void descend3(int maxit){
    for(int it=0;it<maxit;it++){ long long bd=0; int bp=0,bq=0,br=0;
        for(int p=1;p<=N;p++){ long long dp=d1(p); int xp=x[p];
            for(int q=p+1;q<=N;q++){ long long dq=d1(q); int xq=x[q]; long long dpq=dp+dq+8LL*W[p][q]*xp*xq;
                for(int r=q+1;r<=N;r++){ long long d=dpq+d1(r)+8LL*(W[p][r]*xp*x[r]+W[q][r]*xq*x[r]);
                    if(d<bd){bd=d;bp=p;bq=q;br=r;} } } }
        if(bd<0){ flip(bp);flip(bq);flip(br); descend1(); descend2(); } else break; }
}

int main(int argc,char**argv){
    N=650;
    const char* initf=argv[1]; const char* outf=argv[2]; double TL=atof(argv[3]);
    int mode=argc>4?atoi(argv[4]):0;
    if(argc>5){ rs=strtoull(argv[5],0,10); if(!rs) rs=1234567; }
    double t0=now();
    buildW();
    bestE=(long long)1e18;
    /* seed from init file */
    FILE*f=fopen(initf,"r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} } fclose(f);
    computeE(); descend1(); descend2();
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(outf); fprintf(stderr,"init-> E=%lld\n",E); }
    long long restarts=0;
    while(now()-t0<TL){
        int ph=ri(2);
        for(int k=1;k<=N;k++) x[k]=((k+ph)&1)?1:-1;
        int nf=ri(120); for(int k=0;k<nf;k++){int p=1+ri(N); x[p]=-x[p];}
        computeE(); descend1(); descend2();
        if(mode>=1) descend3(20);
        restarts++;
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(outf);
            fprintf(stderr,"  E=%lld t=%.1f rs=%lld\n",bestE,now()-t0,restarts); fflush(stderr); }
    }
    fprintf(stderr,"final best=%lld restarts=%lld\n",bestE,restarts);
    return 0;
}

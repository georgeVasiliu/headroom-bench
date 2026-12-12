#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int *A;
static int Nd[N+1];
static inline int Aat(int i,int j){return A[i*N+j];}

void buildA(void){
    A = malloc(sizeof(int)*N*N);
    for(int d=1; d<=N; d++) Nd[d] = N/d;
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int gd=a;
        int s=0;
        for(int d=1; d<=gd; d++) if(gd%d==0){
            int mi=i/d, mj=j/d; int mx = mi>mj?mi:mj;
            s += Nd[d] - mx + 1;
        }
        A[(i-1)*N+(j-1)]=s;
    }
}

static int x[N+1];
static int g[N+1];   /* |g| <= ~1e6 fits int */

static long long energyOf(int *xx){
    long long E=0;
    for(int i=1;i<=N;i++){ int s=0; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) s += row[j-1]*xx[j]; g[i]=s; }
    for(int i=1;i<=N;i++) E += (long long)xx[i]*g[i];
    return E;
}
long long energyDirect(int *xx){
    long long E=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xx[i]; E+=t*t; } }
    return E;
}
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }

int bestx[N+1]; long long bestE=1000000000000LL;
const char *outf;

void saveBest(void){
    FILE *f=fopen(outf,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
void loadSeq(const char *fn){
    FILE *f=fopen(fn,"r"); if(!f) return;
    int c,k=1; while((c=fgetc(f))!=EOF && k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} }
    fclose(f);
}
static inline void flip(int i){
    int c=-2*x[i]; int *row=&A[(i-1)*N];
    for(int j=1;j<=N;j++) g[j]+=c*row[j-1];
    x[i]=-x[i];
}
/* 1-flip descent with don't-look bits */
long long greedy1(long long E){
    static char dl[N+1];
    memset(dl,0,sizeof(dl));
    int queue[N+1]; int qh=0,qt=0;
    for(int i=1;i<=N;i++) queue[qt++]=i;
    while(qh<qt){
        int i=queue[qh++];
        int delta = -4*x[i]*(g[i]-Aat(i-1,i-1)*x[i]);
        if(delta<0){ E+=delta; flip(i);
            /* re-enable neighbours: all j (dense) -> just push all */
            qh=0;qt=0; for(int j=1;j<=N;j++) queue[qt++]=j;
        }
    }
    return E;
}
/* 2-flip steepest descent */
long long greedy2(long long E){
    static int d1[N+1];
    for(;;){
        int bd=0; int bi=-1,bj=-1;
        for(int i=1;i<=N;i++) d1[i]=-4*x[i]*(g[i]-Aat(i-1,i-1)*x[i]);
        for(int i=1;i<=N;i++){
            int d1i=d1[i]; int xi=x[i]; int *row=&A[(i-1)*N];
            for(int j=i+1;j<=N;j++){
                int d = d1i + d1[j] + 8*xi*x[j]*row[j-1];
                if(d<bd){ bd=d; bi=i; bj=j; }
            }
        }
        if(bi<0) return E;
        E+=bd; flip(bi); flip(bj);
    }
}

int main(int argc,char**argv){
    clock_t t0=clock();
    buildA();
    double timelimit = argc>1?atof(argv[1]):30.0;
    if(argc>2) rngs ^= (unsigned long long)atoll(argv[2])*2654435761ULL+12345;
    for(int i=0;i<20;i++) rnd64();
    outf = argc>3?argv[3]:"/work/best.txt";
    int useg2 = argc>4?atoi(argv[4]):1;
    int maxq  = argc>5?atoi(argv[5]):30;
    loadSeq(outf);
    long long E=energyOf(x);
    bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
    printf("loaded E=%lld\n",E);
    long long curE=E;
    int iters=0; long long g2calls=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
        int q = 2 + rndint(maxq);
        for(int k=0;k<q;k++){ int i=1+rndint(N); E += -4*x[i]*(g[i]-Aat(i-1,i-1)*x[i]); flip(i); }
        E=greedy1(E);
        if(useg2){ E=greedy2(E); g2calls++; }
        iters++;
        if(E<=curE){ curE=E;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(); }
        } else { memcpy(x,bestx,sizeof(int)*(N+1)); E=energyOf(x); curE=E; }
    }
    printf("bestE=%lld direct=%lld iters=%d g2=%lld t=%.1f\n",bestE,energyDirect(bestx),iters,g2calls,(double)(clock()-t0)/CLOCKS_PER_SEC);
    saveBest();
    return 0;
}

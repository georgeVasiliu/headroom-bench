#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int C[N+1][N+1];
static int x[N+1];
static int g[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static clock_t t0;
static double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){
        int L=N/d;
        for(int a=0;a<L;a++) for(int b=a;b<L;b++){
            int v = L-b;
            C[(a+1)*d][(b+1)*d] += v;
            if(a!=b) C[(b+1)*d][(a+1)*d] += v;
        }
    }
}
static long long computeE(void){
    long long e=0;
    for(int i=1;i<=N;i++){ int s=0; const int *ci=C[i]; for(int j=1;j<=N;j++) s+=ci[j]*x[j]; g[i]=s; e += (long long)x[i]*s; }
    return e;
}
static void note(void){ if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); } }
static void writebest(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline long long delta1(int k){
    return -4LL*(long long)x[k]*( (long long)g[k] - (long long)C[k][k]*x[k] );
}
static inline long long delta2(int k,int l){
    long long d = -4LL*((long long)x[k]*g[k] + (long long)x[l]*g[l])
                  + 4LL*(C[k][k]+C[l][l]) + 8LL*(long long)x[k]*x[l]*C[k][l];
    /* subtract double-counted self terms? formula derived for set {k,l}, k!=l */
    return d;
}
static inline void applyflip(int k){
    int s=-2*x[k];
    E += delta1(k);
    x[k]=-x[k];
    const int *ck=C[k];
    for(int j=1;j<=N;j++) g[j]+=ck[j]*s;
}
static void descend(void){
    for(;;){
        long long bd=0; int bk=-1;
        for(int k=1;k<=N;k++){ long long d=delta1(k); if(d<bd){bd=d;bk=k;} }
        if(bk<0) break;
        applyflip(bk); note();
    }
}
static void loadseed(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return; int i=1,c;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    rs = argc>2? strtoull(argv[2],0,10) : 12345ULL;
    int usepair = argc>3? atoi(argv[3]) : 1;
    if(!rs) rs=1;
    buildC(); t0=clock();
    bestE = (long long)1<<62;
    loadseed("/work/best.txt");
    E=computeE(); note();
    fprintf(stderr,"start E=%lld\n",E);
    descend();
    fprintf(stderr,"descended E=%lld\n",E);
    long long iter=0; int cyc=0;
    while(el()<tlimit){
        double T; int mode=cyc&1; cyc++; if(mode) T=15.0+25.0*rndd(); else T=5.0+16.0*rndd();
        double curbest=E;
        int stall=0;
        while(T>0.65 && el()<tlimit){
            for(int t=0;t<N;t++){
                if(usepair && (rnd()&3)==0){
                    int k=1+rndint(N), l=1+rndint(N);
                    if(k==l) continue;
                    long long d=delta2(k,l);
                    if(d<=0 || rndd()<exp(-(double)d/T)){ applyflip(k); applyflip(l); }
                } else {
                    int k=1+rndint(N);
                    long long d=delta1(k);
                    if(d<=0 || rndd()<exp(-(double)d/T)) applyflip(k);
                }
                iter++;
            }
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); writebest(); }
            if(E<curbest){ curbest=E; stall=0; } else stall++;
            T *= mode? 0.995 : 0.962;
            if(mode==0 && stall>25 && (rnd()&7)==0){ /* partial reset */
                memcpy(x,bestx,sizeof(int)*(N+1)); E=computeE(); curbest=E; stall=0;
            }
        }
        descend();
        note();
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); writebest(); }
        /* restart: perturb best */
        memcpy(x,bestx,sizeof(int)*(N+1)); E=computeE();
        int q = (mode? 4+rndint(30) : 2+rndint(14));
        for(int t=0;t<q;t++) applyflip(1+rndint(N));
        descend();
        note();
        fprintf(stderr,"el %.1f best %lld E %lld iter %lld\n",el(),bestE,E,iter);
    }
    if(bestE<E){}
    writebest();
    printf("%lld\n",bestE);
    return 0;
}

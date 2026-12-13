#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NN
#define NN 178
#endif
#define N NN

static int a[N+2];
static int C[N+2];
static int G[N+2];
static int B[N+2];
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }

static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void computeC(void){ for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; } }
static void computeB(void){ for(int p=1;p<=N;p++){ int s=0; int m=p-1<N-p?p-1:N-p; for(int k=1;k<=m;k++) s+=a[p-k]*a[p+k]; B[p]=s; } }

static void writeSeq(const char *fn){
    char buf[N+2]; buf[N]='\n'; buf[N+1]=0;
    for(int i=1;i<=N;i++) buf[i-1]= a[i]>0?'+':'-';
    FILE *f=fopen(fn,"w"); if(!f) return; fputs(buf,f); fclose(f);
}
static int readSeq(const char *fn){
    FILE *f=fopen(fn,"r"); if(!f) return 0;
    int i=1,c;
    while((c=fgetc(f))!=EOF){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; if(i>N) break; }
    fclose(f); return i>N;
}
static void applyFlip(int q){
    int plo=(q+2)/2, phi=(q+N)/2;
    for(int p=plo;p<=phi;p++){ int r=2*p-q; if(r>=1&&r<=N&&r!=q) B[p]-=2*a[q]*a[r]; }
    for(int k=1;k<=N-q;k++) C[k]-= 2*a[q]*a[q+k];
    for(int k=1;k<q;k++)     C[k]-= 2*a[q-k]*a[q];
    a[q]=-a[q];
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
    unsigned long long seed = argc>1? strtoull(argv[1],0,10) : 1ULL;
    double tlimit = argc>2? atof(argv[2]) : 30.0;
    const char *out = argc>3? argv[3] : "best.txt";
    const char *initf = argc>4? argv[4] : 0;
    int tlo = argc>5? atoi(argv[5]) : 7;
    int thi = argc>6? atoi(argv[6]) : 18;
    long long stag = argc>7? atoll(argv[7]) : 20000;
    int verbose = argc>8? atoi(argv[8]) : 0;

    rs = seed*0x9E3779B97F4A7C15ULL + 0x123456789ULL; if(!rs) rs=1;
    for(int i=0;i<60;i++) rnd();

    double t0=now();
    long long bestE = 1LL<<60;
    long long totalIter=0, runs=0;

    while(now()-t0 < tlimit){
        runs++;
        if(initf && runs==1 && readSeq(initf)){ }
        else { for(int i=1;i<=N;i++) a[i]= ri(2)?1:-1; }
        if(a[1]<0) for(int i=1;i<=N;i++) a[i]=-a[i];
        computeC(); computeB();
        long long E = energy();
        int tabu[N+2]; memset(tabu,0,sizeof(tabu));
        long long lastImp=0;
        if(E<bestE){ bestE=E; writeSeq(out); }
        for(long long iter=1;;iter++){
            totalIter++;
            for(int x=2;x<=N;x++){
                int s=0;
                for(int d=1; d<=x-1; d++) s += a[x-d]*C[d];
                for(int d=1; d<=N-x; d++) s += a[x+d]*C[d];
                G[x]= a[x]*s;
            }
            long long bd = 1LL<<60; int bx=-1;
            for(int x=2;x<=N;x++){
                long long d = 4LL*((N-1)+2*B[x]) - 4LL*G[x];
                if(tabu[x]>iter && !(E+d < bestE)) continue;
                if(d<bd || (d==bd && (rnd()&1))){ bd=d; bx=x; }
            }
            if(bx<0) break;
            applyFlip(bx);
            tabu[bx] = (int)(iter + tlo + ri(thi-tlo+1));
            E = energy();
            if(E<bestE){ bestE=E; lastImp=iter; writeSeq(out);
                if(verbose) fprintf(stderr,"run %lld iter %lld E=%lld F=%.4f t=%.1f\n",runs,totalIter,bestE,(double)N*N/(2.0*bestE),now()-t0);
            }
            if(iter-lastImp > stag) break;
            if((iter & 127)==0 && now()-t0>tlimit) break;
        }
        if(now()-t0>tlimit) break;
    }
    fprintf(stderr,"done runs=%lld iters=%lld bestE=%lld F=%.4f time=%.1f\n",runs,totalIter,bestE,(double)N*N/(2.0*bestE),now()-t0);
    return 0;
}

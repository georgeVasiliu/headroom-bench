#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;

static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xrand(void){rngs^=rngs<<7; rngs^=rngs>>9; return rngs;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}

static void recompute(void){
    E=0;
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
        C[k]=c; E+=(long long)c*c;
    }
}
static inline long long delta(int i){
    long long d=0; int ai=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        if(i+k<N) s+=a[i+k];
        if(i-k>=0) s+=a[i-k];
        int dc=-2*ai*s;
        d += 2LL*C[k]*dc + (long long)dc*dc;
    }
    return d;
}
static inline void apply(int i){
    int ai=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        if(i+k<N) s+=a[i+k];
        if(i-k>=0) s+=a[i-k];
        C[k] += -2*ai*s;
    }
    a[i]=-ai;
    // E recompute delta to avoid drift? use delta
    // caller passes d; we'll recompute E exactly occasionally
}
static inline long long energy(void){
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e;
}

static int besta[N]; static long long bestE=LLONG_MAX;
static void savebest(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    long long seconds = argc>1?atoll(argv[1]):10;
    rngs ^= (unsigned long long)time(NULL)*2654435761ULL + (unsigned long long)getpid();
    if(argc>2) rngs ^= (unsigned long long)atoll(argv[2])*0x9e3779b97f4a7c15ULL;
    time_t start=time(NULL);
    long long iters=0, restarts=0;
    int tabu[N];
    // initialize best random
    for(int i=0;i<N;i++){a[i]=(rnd(2)?1:-1);}
    recompute();
    if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest();}
    while(time(NULL)-start < seconds){
        // restart: random around best or fresh
        if(restarts%3==0){
            for(int i=0;i<N;i++) a[i]=(rnd(2)?1:-1);
        } else {
            memcpy(a,besta,sizeof(a));
            int flips=2+rnd(10);
            for(int t=0;t<flips;t++) a[rnd(N)]*=-1;
        }
        recompute();
        for(int i=0;i<N;i++) tabu[i]=0;
        long long iter=0;
        long long lastimp=0;
        int tenurebase=5+rnd(12);
        while(iter-lastimp < 20000 && time(NULL)-start < seconds){
            int bj=-1; long long bd=LLONG_MAX; int ties=0;
            for(int i=0;i<N;i++){
                long long d=delta(i);
                int allowed = (tabu[i]<=iter) || (E+d<bestE);
                if(!allowed) continue;
                if(d<bd){bd=d; bj=i; ties=1;}
                else if(d==bd){ties++; if(rnd(ties)==0) bj=i;}
            }
            if(bj<0){ // all tabu: choose best regardless
                for(int i=0;i<N;i++){long long d=delta(i); if(d<bd){bd=d;bj=i;}}
            }
            E += bd;
            apply(bj);
            if((iter&1023)==0) E=energy();
            tabu[bj]=iter+1+rnd(tenurebase);
            iter++; iters++;
            if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a)); savebest(); lastimp=iter;}
        }
        restarts++;
        if((restarts&15)==0) fprintf(stderr,"t=%ld restarts=%lld iters=%lld bestE=%lld\n",(long)(time(NULL)-start),restarts,iters,bestE);
    }
    fprintf(stderr,"DONE restarts=%lld iters=%lld bestE=%lld\n",restarts,iters,bestE);
    return 0;
}

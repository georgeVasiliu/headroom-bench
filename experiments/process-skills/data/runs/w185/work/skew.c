#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <unistd.h>
#define N 178
#define M 89
static int a[N];
static int C[N];
static long long E;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xrand(void){rngs^=rngs<<7; rngs^=rngs>>9; return rngs;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
static void setfromx(int*x){for(int p=0;p<M;p++){a[p]=x[p]; a[N-1-p]=(p&1)?x[p]:-x[p];}}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline long long d_pair(int p){
    int q=N-1-p; long long d=0;
    for(int k=1;k<N;k++){
        int s=0;
        int r=p;
        if(r+k<N)s+=a[r+k]; if(r-k>=0)s+=a[r-k];
        r=q;
        if(r+k<N)s+=a[r+k]; if(r-k>=0)s+=a[r-k];
        int dc=-2*(a[p]+a[q])*0; // wrong
        // delta = sum over flipped r of -2*a_r*(neighbors), but pair sign: actual formula sum_r -2 a_r * s_r
        dc = -2*a[p]*( (p+k<N?a[p+k]:0)+(p-k>=0?a[p-k]:0) )
             -2*a[q]*( (q+k<N?a[q+k]:0)+(q-k>=0?a[q-k]:0) );
        d += 2LL*C[k]*dc + (long long)dc*dc;
    }
    return d;
}
static inline void apply_pair(int p){
    int q=N-1-p;
    for(int k=1;k<N;k++){
        int dc = -2*a[p]*( (p+k<N?a[p+k]:0)+(p-k>=0?a[p-k]:0) )
                 -2*a[q]*( (q+k<N?a[q+k]:0)+(q-k>=0?a[q-k]:0) );
        C[k]+=dc;
    }
    a[p]=-a[p]; a[q]=-a[q];
}
static long long energy(void){long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];return e;}
static int besta[N]; static long long bestE=LLONG_MAX;
static void savebest(void){FILE*f=fopen("/work/best_skew.txt","w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
    long long seconds=argc>1?atoll(argv[1]):10;
    rngs^=(unsigned long long)time(NULL)*2654435761ULL+(unsigned long long)getpid();
    if(argc>2)rngs^=(unsigned long long)atoll(argv[2])*0x9e3779b97f4a7c15ULL;
    time_t start=time(NULL); long long iters=0,restarts=0;
    int tabu[M];
    for(int i=0;i<M;i++){a[i]=rnd(2)?1:-1;}
    setfromx(a); // careful a first half used as x; setfromx reads x=a, okay
    recompute();
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();}
    while(time(NULL)-start<seconds){
        if(restarts%3==0){int x[M];for(int i=0;i<M;i++)x[i]=rnd(2)?1:-1;setfromx(x);}
        else {memcpy(a,besta,sizeof(a));int fl=1+rnd(8);for(int t=0;t<fl;t++){int p=rnd(M),q=N-1-p;a[p]*=-1;a[q]*=-1;}}
        recompute();for(int i=0;i<M;i++)tabu[i]=0;
        long long iter=0,lastimp=0;int tb=4+rnd(10);
        while(iter-lastimp<30000 && time(NULL)-start<seconds){
            int bj=-1;long long bd=LLONG_MAX;int ties=0;
            for(int p=0;p<M;p++){
                long long d=d_pair(p);
                int allowed=(tabu[p]<=iter)||(E+d<bestE);
                if(!allowed)continue;
                if(d<bd){bd=d;bj=p;ties=1;} else if(d==bd){ties++;if(rnd(ties)==0)bj=p;}
            }
            if(bj<0){for(int p=0;p<M;p++){long long d=d_pair(p);if(d<bd){bd=d;bj=p;}}}
            E+=bd;apply_pair(bj);if((iter&1023)==0)E=energy();
            tabu[bj]=iter+1+rnd(tb);iter++;iters++;
            if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();lastimp=iter;}
        }
        restarts++;
        if((restarts&15)==0)fprintf(stderr,"t=%ld r=%lld it=%lld bestE=%lld\n",(long)(time(NULL)-start),restarts,iters,bestE);
    }
    fprintf(stderr,"DONE r=%lld it=%lld bestE=%lld\n",restarts,iters,bestE);
    return 0;
}

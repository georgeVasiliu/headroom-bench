#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <unistd.h>
#define N 177
#define M 89
static int a[N]; static int C[N]; static long long E;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xrand(void){rngs^=rngs<<7;rngs^=rngs>>9;return rngs;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
static void setfromx(int*x){for(int p=0;p<M;p++){a[p]=x[p];int q=N-1-p;if(q!=p)a[q]=(p&1)?-x[p]:x[p];}}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline int dcflip(int r,int k){int s=0;if(r+k<N)s+=a[r+k];if(r-k>=0)s+=a[r-k];return -2*a[r]*s;}
static inline long long d_pair(int p){
    int q=N-1-p; long long d=0;
    if(p==q){for(int k=1;k<N;k++){int dc=dcflip(p,k);d+=dc*(2*C[k]+dc);}return d;}
    int corr=abs(p-q), cv=4*a[p]*a[q];
    for(int k=1;k<N;k++){int dc=dcflip(p,k)+dcflip(q,k);if(k==corr)dc+=cv;d+=dc*(2*C[k]+dc);}
    return d;
}
static inline void apply_pair(int p){int q=N-1-p;if(p==q){for(int k=1;k<N;k++)C[k]+=dcflip(p,k);a[p]=-a[p];return;}int corr=abs(p-q),cv=4*a[p]*a[q];for(int k=1;k<N;k++){int dc=dcflip(p,k)+dcflip(q,k);if(k==corr)dc+=cv;C[k]+=dc;}a[p]=-a[p];a[q]=-a[q];}
static long long energy(void){long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];return e;}
static int besta[N];static long long bestE=LLONG_MAX;
static void savebest(void){FILE*f=fopen("/work/best177.txt","w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
    long long seconds=argc>1?atoll(argv[1]):10;long long stag=argc>2?atoll(argv[2]):100000;
    int tmin=argc>3?atoi(argv[3]):10,trange=argc>4?atoi(argv[4]):15;
    if(argc>5)rngs^=(unsigned long long)atoll(argv[5])*0x9e3779b97f4a7c15ULL;
    rngs^=(unsigned long long)time(NULL)*2654435761ULL+(unsigned long long)getpid();
    time_t start=time(NULL);long long iters=0,restarts=0;int tabu[M];
    for(int i=0;i<M;i++)a[i]=rnd(2)?1:-1;setfromx(a);recompute();
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();}
    while(time(NULL)-start<seconds){
        if(restarts%4==0){int x[M];for(int i=0;i<M;i++)x[i]=rnd(2)?1:-1;setfromx(x);}
        else{memcpy(a,besta,sizeof(a));int fl=1+rnd(12);for(int t=0;t<fl;t++){int p=rnd(M),q=N-1-p;a[p]*=-1;if(q!=p)a[q]*=-1;}}
        recompute();for(int i=0;i<M;i++)tabu[i]=0;
        long long iter=0,lastimp=0;
        while(iter-lastimp<stag&&time(NULL)-start<seconds){
            int bj=-1;long long bd=LLONG_MAX;int ties=0;
            for(int p=0;p<M;p++){long long d=d_pair(p);if(tabu[p]>iter&&E+d>=bestE)continue;if(d<bd){bd=d;bj=p;ties=1;}else if(d==bd){ties++;if(rnd(ties)==0)bj=p;}}
            if(bj<0){for(int p=0;p<M;p++){long long d=d_pair(p);if(d<bd){bd=d;bj=p;}}}
            E+=bd;apply_pair(bj);if((iter&2047)==0)E=energy();tabu[bj]=iter+1+rnd(tmin+trange);iter++;iters++;
            if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();lastimp=iter;fprintf(stderr,"NEW t=%ld it=%lld E=%lld r=%lld\n",(long)(time(NULL)-start),iters,bestE,restarts);}
        }
        restarts++;
    }
    fprintf(stderr,"DONE r=%lld it=%lld bestE=%lld\n",restarts,iters,bestE);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <unistd.h>
#define N 178
static int a[N]; static int C[N]; static long long E;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xrand(void){rngs^=rngs<<7;rngs^=rngs>>9;return rngs;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline long long delta(int i){
    long long d=0; int ai=a[i]; int m=i<N-1-i?i:N-1-i;
    for(int k=1;k<=m;k++){int s=a[i-k]+a[i+k];int dc=-2*ai*s;d+=dc*(2*C[k]+dc);}
    if(i<N-1-i){for(int k=m+1;k<=N-1-i;k++){int s=a[i+k];int dc=-2*ai*s;d+=dc*(2*C[k]+dc);}}
    else {for(int k=m+1;k<=i;k++){int s=a[i-k];int dc=-2*ai*s;d+=dc*(2*C[k]+dc);}}
    return d;
}
static inline void apply(int i){
    int ai=a[i]; int m=i<N-1-i?i:N-1-i;
    for(int k=1;k<=m;k++) C[k]+=-2*ai*(a[i-k]+a[i+k]);
    if(i<N-1-i){for(int k=m+1;k<=N-1-i;k++) C[k]+=-2*ai*a[i+k];}
    else {for(int k=m+1;k<=i;k++) C[k]+=-2*ai*a[i-k];}
    a[i]=-ai;
}
static long long energy(void){long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];return e;}
static int besta[N]; static long long bestE=LLONG_MAX;
static void savebest(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void load(const char*path){FILE*f=fopen(path,"r");if(!f)return;int ch,i=0;while((ch=fgetc(f))!=EOF&&i<N){if(ch=='+')a[i++]=1;else if(ch=='-')a[i++]=-1;}fclose(f);}
int main(int argc,char**argv){
    long long seconds=argc>1?atoll(argv[1]):10;
    long long stag=argc>2?atoll(argv[2]):100000;
    int tmin=argc>3?atoi(argv[3]):10;
    int trange=argc>4?atoi(argv[4]):15;
    int K=argc>5?atoi(argv[5]):15;
    const char*out=argc>6?argv[6]:"/work/best6.txt";
    const char*seedfile=argc>7?argv[7]:"";
    if(argc>8)rngs^=(unsigned long long)atoll(argv[8])*0x9e3779b97f4a7c15ULL;
    rngs^=(unsigned long long)time(NULL)*2654435761ULL+(unsigned long long)getpid();
    time_t start=time(NULL);long long iters=0,restarts=0;
    int tabu[N];
    if(seedfile[0])load(seedfile); else for(int i=0;i<N;i++)a[i]=rnd(2)?1:-1;
    recompute();
    bestE=E;memcpy(besta,a,sizeof(a));savebest(out);
    int first=1;
    while(time(NULL)-start<seconds){
        if(!first){
            if(restarts%4==0){for(int i=0;i<N;i++)a[i]=rnd(2)?1:-1;}
            else {memcpy(a,besta,sizeof(a));int fl=1+rnd(K);for(int t=0;t<fl;t++)a[rnd(N)]*=-1;}
            recompute();
        }
        first=0;
        for(int i=0;i<N;i++)tabu[i]=0;
        long long iter=0,lastimp=0;
        while(iter-lastimp<stag && time(NULL)-start<seconds){
            int bj=-1;long long bd=LLONG_MAX;int ties=0;
            for(int i=0;i<N;i++){
                long long d=delta(i);
                if(tabu[i]>iter && E+d>=bestE) continue;
                if(d<bd){bd=d;bj=i;ties=1;}else if(d==bd){ties++;if(rnd(ties)==0)bj=i;}
            }
            if(bj<0){for(int i=0;i<N;i++){long long d=delta(i);if(d<bd){bd=d;bj=i;}}}
            E+=bd;apply(bj);if((iter&2047)==0)E=energy();
            tabu[bj]=iter+1+rnd(tmin+trange);iter++;iters++;
            if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest(out);lastimp=iter;
                fprintf(stderr,"NEW t=%ld it=%lld E=%lld r=%lld\n",(long)(time(NULL)-start),iters,bestE,restarts);}
        }
        restarts++;
    }
    fprintf(stderr,"DONE out=%s r=%lld it=%lld bestE=%lld\n",out,restarts,iters,bestE);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define PAD (3*N)

static int a[N];
static int A[PAD];
static int C[N];
static long long E;
static int tabu[N];
static unsigned long long rs;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void syncA(void){ for(int i=0;i<N;i++) A[N+i]=a[i]; }

static long long computeE(void){
    long long e=0;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
    return e;
}

static inline long long flipdelta(int i){
    int ai=A[N+i];
    int s1=0,s2=0;
    const int *p=A+N+i;
    for(int k=1;k<N;k++){
        int t=p[-k]+p[k];
        s1+=C[k]*t; s2+=t*t;
    }
    return -4LL*ai*s1 + 4LL*s2;
}

static inline void doflip(int i,long long d){
    int ai=A[N+i];
    int *p=A+N+i;
    for(int k=1;k<N;k++){
        int t=p[-k]+p[k];
        C[k]-=2*ai*t;
    }
    a[i]=-ai; A[N+i]=-ai;
    E+=d;
}

static long long bestE;
static int besta[N];

static void savebest(const char *path){
    FILE *f=fopen(path,"w");
    if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static void setbest(long long e){
    bestE=e;
    memcpy(besta,a,sizeof(a));
    savebest("/work/solution.txt");
    fprintf(stderr,"new best E=%lld score=%lld\n",e,(long long)(15842000000LL/e));
    fflush(stderr);
}

static void randominit(void){
    for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    syncA(); E=computeE();
}

int main(int argc,char**argv){
    long long maxsteps = 200000000LL;
    long long stagnation = 60000;
    int tenurelo=8, tenurehi=16;
    unsigned long long seed=12345;
    if(argc>1) seed=strtoull(argv[1],0,10);
    if(argc>2) maxsteps=atoll(argv[2]);
    if(argc>3) stagnation=atoll(argv[3]);
    if(argc>4) tenurelo=atoi(argv[4]);
    if(argc>5) tenurehi=atoi(argv[5]);
    rs = seed*6364136223846793005ULL + 1442695040888963407ULL;
    if(!rs) rs=88172645463325252ULL;
    for(int i=0;i<100;i++) xr();

    // seed from existing best if present
    bestE=LLONG_MAX;
    FILE *f=fopen("/work/seed.txt","r");
    if(f){
        char buf[4096]; int n=0; int c;
        while((c=fgetc(f))!=EOF && n<4096){ if(c=='+') buf[n++]=1; else if(c=='-') buf[n++]=-1; }
        fclose(f);
        if(n==N){ memcpy(a,buf,sizeof(a)); syncA(); E=computeE(); setbest(E); }
    }
    if(bestE==LLONG_MAX){ randominit(); setbest(E); }

    long long iter=0, lastimprove=0;
    int restartcount=0;
    while(iter<maxsteps){
        iter++;
        int off=rnd(N);
        int bi=-1; long long bd=LLONG_MAX;
        for(int j=0;j<N;j++){
            int i=off+j; if(i>=N) i-=N;
            long long d=flipdelta(i);
            if(tabu[i]>=iter && !(E+d<bestE)) continue;
            if(d<bd){ bd=d; bi=i; }
        }
        if(bi<0){ bi=rnd(N); bd=flipdelta(bi); }
        doflip(bi,bd);
        tabu[bi]=iter+tenurelo+rnd(tenurehi-tenurelo+1);
        if(E<bestE){ setbest(E); lastimprove=iter; }
        if(iter-lastimprove>stagnation){
            restartcount++;
            randominit();
            lastimprove=iter;
            for(int i=0;i<N;i++) tabu[i]=0;
        }
    }
    fprintf(stderr,"done best=%lld restarts=%d steps=%lld\n",bestE,restartcount,iter);
    return 0;
}

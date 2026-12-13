#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
static int a[N], C[N], tabu[N], bestv[N];
static long long bestE;
static const char*outp;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute(void){ for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; } }
static inline void doflip(int j){
    int aj=a[j]; int m = j<N-1-j? j : N-1-j;
    for(int k=1;k<=m;k++) C[k] -= 2*aj*(a[j+k]+a[j-k]);
    for(int k=m+1;k<N;k++){ int s=(j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0); if(s) C[k] -= 2*aj*s; }
    a[j]=-aj;
}
static inline long long df(int j){
    int aj=a[j]; long long S=0; int T=0; int m = j<N-1-j? j : N-1-j;
    for(int k=1;k<=m;k++){ int s=a[j+k]+a[j-k]; S+=(long long)C[k]*s; T+=a[j+k]*a[j-k]; }
    for(int k=m+1;k<N;k++){ int s=(j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0); S+=(long long)C[k]*s; }
    return -4LL*aj*S + 8LL*T + 4LL*(N-1);
}
static void save(void){ FILE*f=fopen(outp,"w"); for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }

int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    rs=argc>2?(unsigned long long)atoll(argv[2]):12345;
    const char*seedf=argc>3?argv[3]:"solution.txt";
    outp=argc>4?argv[4]:"best8.txt";
    int tenure=argc>5?atoi(argv[5]):12;
    FILE*f=fopen(seedf,"r"); int n=0,ch;
    while(f && (ch=fgetc(f))!=EOF && n<N){ if(ch=='+')a[n++]=1; else if(ch=='-')a[n++]=-1; }
    if(f) fclose(f);
    if(n!=N) for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    recompute();
    bestE=LLONG_MAX;
    double t0=now();
    long long iters=0, tries=0;
    int cur[N];
    /* initial TS */
    for(int i=0;i<N;i++) tabu[i]=0;
    long long E=energy();
    if(E<bestE){ bestE=E; memcpy(bestv,a,sizeof(a)); save(); }
    while(now()-t0<tlim){
        memcpy(a,bestv,sizeof(a)); recompute(); E=energy();
        int p=2+(int)(rnd()%9u);
        for(int q=0;q<p;q++){ int j=(int)(rnd()%(unsigned)N); a[j]=-a[j]; }
        recompute(); E=energy();
        for(int i=0;i<N;i++) tabu[i]=0;
        long long it=0,lastimp=0, lb=E; int cb[N]; memcpy(cb,a,sizeof(a));
        while(it-lastimp<2000){
            int bj=-1; long long bd=LLONG_MAX;
            for(int j=0;j<N;j++){
                long long d=df(j);
                if(tabu[j]>it && E+d>=bestE) continue;
                if(d<bd){ bd=d; bj=j; }
            }
            if(bj<0){ for(int i=0;i<N;i++) tabu[i]=0; continue; }
            doflip(bj); E+=bd; tabu[bj]=it+tenure; it++;
            if(E<lb){ lb=E; lastimp=it; memcpy(cb,a,sizeof(a)); }
            if(E<bestE){ bestE=E; memcpy(bestv,a,sizeof(a)); save(); }
        }
        tries++; iters+=it;
    }
    fprintf(stderr,"bestE=%lld tries=%lld iters=%lld\n",bestE,tries,iters);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define MAXP 32

static int a[N];
static int C[N];
static int tabu[N];
static long long bestE;
static const char*outp;

static int pop[MAXP][N];
static long long popE[MAXP];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned long long rndm(unsigned long long m){ return rnd()%m; }

static inline long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
}
static inline void doflip(int j){
    int aj=a[j];
    int m = j<N-1-j? j : N-1-j;
    for(int k=1;k<=m;k++) C[k] -= 2*aj*(a[j+k]+a[j-k]);
    for(int k=m+1;k<N;k++){
        int s=(j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0);
        if(s) C[k] -= 2*aj*s;
    }
    a[j]=-aj;
}
static inline long long df(int j){
    int aj=a[j]; long long S=0; int T=0;
    int m = j<N-1-j? j : N-1-j;
    for(int k=1;k<=m;k++){ int s=a[j+k]+a[j-k]; S+=(long long)C[k]*s; T+=a[j+k]*a[j-k]; }
    for(int k=m+1;k<N;k++){
        int s=(j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0);
        S+=(long long)C[k]*s;
    }
    return -4LL*aj*S + 8LL*T + 4LL*(N-1);
}
static void save(void){
    FILE*f=fopen(outp,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline void offer(long long E){ if(E<bestE){ bestE=E; save(); } }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }

static int tenure=12;
static long long ts_run(long long stall, int psize, int *outbest, long long *outE){
    long long E=energy();
    int cur[N]; memcpy(cur,a,sizeof(a));
    long long localbest=E;
    for(int i=0;i<N;i++) tabu[i]=0;
    long long it=0,lastimp=0;
    while(1){
        int bj=-1; long long bd=LLONG_MAX;
        for(int j=0;j<N;j++){
            long long d=df(j);
            if(tabu[j]>it && E+d>=bestE) continue;
            if(d<bd){ bd=d; bj=j; }
        }
        if(bj<0){ for(int i=0;i<N;i++) tabu[i]=0; continue; }
        doflip(bj); E+=bd; tabu[bj]=it+tenure; it++;
        if(E<localbest){ localbest=E; lastimp=it; memcpy(cur,a,sizeof(a)); }
        offer(E);
        if(it-lastimp>stall) break;
    }
    if(outbest){ memcpy(outbest,cur,sizeof(cur)); *outE=localbest; }
    return localbest;
}

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?(unsigned long long)atoll(argv[2]):88172645463325252ULL;
    int PS = argc>3?atoi(argv[3]):20;
    outp = argc>4?argv[4]:"best.txt";
    const char*seedf = argc>5?argv[5]:0;
    long long stall = argc>6?atoll(argv[6]):3000;
    if(PS>MAXP) PS=MAXP;
    bestE=LLONG_MAX;
    double t0=now();
    int tmp[N]; long long te;
    for(int p=0;p<PS;p++){
        if(p==0 && seedf){
            FILE*f=fopen(seedf,"r");
            int n=0;
            if(f){
                int ch;
                while((ch=fgetc(f))!=EOF && n<N){
                    if(ch=='+'){ a[n++]=1; }
                    else if(ch=='-'){ a[n++]=-1; }
                }
                fclose(f);
            }
            if(n!=N) for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
        } else {
            for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
        }
        recompute();
        ts_run(4000,8,tmp,&te);
        memcpy(pop[p],tmp,sizeof(tmp)); popE[p]=te;
    }
    long long gens=0;
    while(now()-t0<tlim){
        int i1=(int)rndm(PS), i2=(int)rndm(PS);
        int p1 = popE[i1]<popE[i2]?i1:i2;
        int j1=(int)rndm(PS), j2=(int)rndm(PS);
        int p2 = popE[j1]<popE[j2]?j1:j2;
        if(p2==p1) p2=(p1+1+(int)rndm(PS-1))%PS;
        int rev = (int)rndm(2);
        for(int i=0;i<N;i++) a[i] = (rnd()&1)?pop[p1][i]:pop[p2][rev? N-1-i : i];
        int nm = (int)rndm(5);
        for(int q=0;q<nm;q++){ int j=(int)rndm(N); a[j]=-a[j]; }
        recompute();
        ts_run(stall,8,tmp,&te);
        int worst=0; for(int p=1;p<PS;p++) if(popE[p]>popE[worst]) worst=p;
        int dup=0;
        for(int p=0;p<PS;p++) if(popE[p]==te && memcmp(pop[p],tmp,sizeof(tmp))==0){ dup=1; break; }
        if(!dup && te<popE[worst]){ memcpy(pop[worst],tmp,sizeof(tmp)); popE[worst]=te; }
        else if(rndm(25)==0){
            for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
            recompute(); ts_run(stall,8,tmp,&te);
            if(te<popE[worst]){ memcpy(pop[worst],tmp,sizeof(tmp)); popE[worst]=te; }
        }
        gens++;
    }
    fprintf(stderr,"bestE=%lld gens=%lld\n",bestE,gens);
    return 0;
}

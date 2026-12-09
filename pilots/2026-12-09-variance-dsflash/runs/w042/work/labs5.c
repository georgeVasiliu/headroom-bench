#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define N 178
static int a[N];
static int C[N];
static long long bestE;
static int tabu[N];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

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
static const char*outp;
static void save(void){
    FILE*f=fopen(outp,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline void offer(long long E){ if(E<bestE){ bestE=E; save(); } }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }

/* ---------- TS full neighborhood with ILS ---------- */
static void run_ts(double tlim, int tenure, long long stall, int psize, int maxsteps){
    double t0=now();
    int cur[N];
    for(int i=0;i<N;i++){ a[i]=(rnd()&1)?1:-1; tabu[i]=0; }
    recompute();
    long long E=energy(); offer(E);
    long long localbest=E; memcpy(cur,a,sizeof(a));
    long long it=0,lastimp=0;
    while(1){
        if((it&63)==0 && now()-t0>tlim) break;
        if(maxsteps && it>maxsteps) break;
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
        if(it-lastimp>stall){
            memcpy(a,cur,sizeof(a)); recompute(); E=energy();
            for(int i=0;i<N;i++) tabu[i]=0;
            for(int p=0;p<psize;p++){ int j=(int)(rnd()%(unsigned)N); doflip(j); tabu[j]=it+tenure; }
            E=energy(); it++; lastimp=it; offer(E);
        }
    }
}

/* ---------- plateau / self-avoiding walk ---------- */
static void run_walk(double tlim, int tenure, long long stall){
    double t0=now();
    int cur[N];
    for(int i=0;i<N;i++){ a[i]=(rnd()&1)?1:-1; tabu[i]=0; }
    recompute();
    long long E=energy(); offer(E);
    long long localbest=E; memcpy(cur,a,sizeof(a));
    long long it=0, lastimp=0;
    while(1){
        if((it&255)==0 && now()-t0>tlim) break;
        int j=(int)(rnd()%(unsigned)N);
        it++;
        if(tabu[j]>it) continue;
        long long d=df(j);
        if(d<=0){
            doflip(j); E+=d; tabu[j]=it+tenure;
            if(E<localbest){ localbest=E; lastimp=it; memcpy(cur,a,sizeof(a)); offer(E); }
        }
        if(it-lastimp>stall){
            memcpy(a,cur,sizeof(a)); recompute(); E=energy();
            for(int i=0;i<N;i++) tabu[i]=0;
            int p=1+(int)(rnd()%20u);
            for(int q=0;q<p;q++){ int jj=(int)(rnd()%(unsigned)N); doflip(jj); tabu[jj]=it+tenure; }
            E=energy(); lastimp=it; offer(E);
        }
    }
}

/* ---------- SA ---------- */
static void run_sa(double tlim, double T0, double alpha, int inner){
    double t0=now();
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    recompute();
    long long E=energy(); offer(E);
    double T=T0;
    while(1){
        for(int it=0;it<inner;it++){
            int j=(int)(rnd()%(unsigned)N);
            long long d=df(j);
            if(d<=0 || rnd01()<exp(-(double)d/T)){
                doflip(j); E+=d; offer(E);
            }
        }
        T*=alpha;
        if(T<0.05){ T=T0; for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; recompute(); E=energy(); offer(E); }
        if(now()-t0>tlim) break;
    }
}

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?(unsigned long long)atoll(argv[2]):88172645463325252ULL;
    int mode = argc>3?atoi(argv[3]):0;
    outp = argc>4?argv[4]:"best.txt";
    bestE=LLONG_MAX;
    if(mode==0) run_ts(tlim,12,20000,10,0);
    else if(mode==1) run_walk(tlim, argc>5?atoi(argv[5]):20, argc>6?atoll(argv[6]):200000);
    else if(mode==2) run_sa(tlim,1500,0.995,356);
    else { /* portfolio */
        double t0=now();
        double slice=tlim/3.0;
        run_ts(slice,12,20000,10,0);
        run_walk(slice,20,2000);
        run_ts(tlim-(now()-t0),12,20000,10,0);
    }
    fprintf(stderr,"mode=%d bestE=%lld\n",mode,bestE);
    return 0;
}

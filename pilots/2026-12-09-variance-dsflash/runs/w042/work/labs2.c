#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
static int a[N];
static int C[N];
static int besta[N];
static long long bestE;
static int tabu[N];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static inline long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
}
/* delta energy of flipping j */
static inline long long deltaflip(int j){
    int aj=a[j]; long long S=0; int T=0;
    int m = j<N-1-j? j : N-1-j;
    for(int k=1;k<=m;k++){ int s=a[j+k]+a[j-k]; S += (long long)C[k]*s; T += a[j+k]*a[j-k]; }
    for(int k=m+1;k<N;k++){
        int s = (j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0);
        S += (long long)C[k]*s;
    }
    return -4*aj*S + 4LL*(N-1) + 8LL*T;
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
static void save(const char*out){
    FILE*f=fopen(out,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?(unsigned long long)atoll(argv[2]):88172645463325252ULL;
    int tenure = argc>3?atoi(argv[3]):12;
    long long stall = argc>4?atoll(argv[4]):2000;
    const char*out = argc>5?argv[5]:"best.txt";
    bestE=LLONG_MAX;
    double t0=now();
    long long iters=0, restarts=0;
    int curbest[N];
    while(1){
        if((iters&1023)==0 && now()-t0>tlim) break;
        for(int i=0;i<N;i++){ a[i]=(rnd()&1)?1:-1; tabu[i]=0; }
        recompute();
        long long E=energy();
        long long localbest=E; memcpy(curbest,a,sizeof(a));
        long long lastimp=0;
        long long it=0;
        while(it-lastimp<stall){
            int bj=-1; long long bf=LLONG_MAX;
            for(int j=0;j<N;j++){
                int aj=a[j]; long long S=0; int T=0;
                int m = j<N-1-j? j : N-1-j;
                for(int k=1;k<=m;k++){ int s=a[j+k]+a[j-k]; S+=(long long)C[k]*s; T+=a[j+k]*a[j-k]; }
                for(int k=m+1;k<N;k++){
                    int s=(j+k<N)?a[j+k]:((j-k>=0)?a[j-k]:0);
                    S+=(long long)C[k]*s;
                }
                long long f = -4LL*aj*S + 8LL*T;  /* delta = f + 4(N-1) */
                long long d = f + 4LL*(N-1);
                if(tabu[j]>it && E+d>=bestE) continue;
                if(f<bf){ bf=f; bj=j; }
            }
            if(bj<0) break;
            long long d = bf + 4LL*(N-1);
            doflip(bj);
            E+=d;
            tabu[bj]=it+tenure;
            it++;
            if(E<localbest){ localbest=E; lastimp=it; memcpy(curbest,a,sizeof(a)); }
            if(E<bestE){
                bestE=E; memcpy(besta,a,sizeof(a)); save(out);
            }
        }
        iters+=it; restarts++;
        /* also consider curbest for restart injection? just random restart */
    }
    fprintf(stderr,"bestE=%lld restarts=%lld iters=%lld\n",bestE,restarts,iters);
    return 0;
}

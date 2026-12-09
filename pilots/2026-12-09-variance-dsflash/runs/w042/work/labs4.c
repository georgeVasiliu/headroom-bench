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
static void save(const char*out){
    FILE*f=fopen(out,"w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }

static const char*outp;
static void offer(long long E){
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); save(outp); }
}

int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):10.0;
    rs = argc>2?(unsigned long long)atoll(argv[2]):88172645463325252ULL;
    int tenure = argc>3?atoi(argv[3]):12;
    long long stall = argc>4?atoll(argv[4]):2000;
    int psize = argc>5?atoi(argv[5]):8;
    int nsamp = argc>6?atoi(argv[6]):0;   /* 0 = full neighborhood */
    outp = argc>7?argv[7]:"best.txt";
    bestE=LLONG_MAX;
    double t0=now();
    long long iters=0, restarts=0;
    int cur[N];
    for(int i=0;i<N;i++){ a[i]=(rnd()&1)?1:-1; tabu[i]=0; }
    recompute();
    long long E=energy(); offer(E);
    long long localbest=E; memcpy(cur,a,sizeof(a));
    long long it=0, lastimp=0;
    int order[N];
    while(1){
        if((it&63)==0 && now()-t0>tlim) break;
        int bj=-1; long long bd=LLONG_MAX;
        if(nsamp<=0 || nsamp>=N){
            for(int j=0;j<N;j++){
                long long d=df(j);
                if(tabu[j]>it && E+d>=bestE) continue;
                if(d<bd){ bd=d; bj=j; }
            }
        } else {
            for(int t=0;t<N;t++) order[t]=t;
            for(int t=0;t<nsamp;t++){ int r=t+(int)(rnd()%(unsigned)(N-t)); int tmp=order[t]; order[t]=order[r]; order[r]=tmp; }
            for(int t=0;t<nsamp;t++){
                int j=order[t];
                long long d=df(j);
                if(tabu[j]>it && E+d>=bestE) continue;
                if(d<bd){ bd=d; bj=j; }
            }
        }
        if(bj<0){ /* all tabu: clear */
            for(int i=0;i<N;i++) tabu[i]=0;
            continue;
        }
        doflip(bj);
        E+=bd;
        tabu[bj]=it+tenure;
        it++;
        if(E<localbest){ localbest=E; lastimp=it; memcpy(cur,a,sizeof(a)); }
        if(E<bestE){ offer(E); }
        if(it-lastimp>stall){
            memcpy(a,cur,sizeof(a));
            recompute();
            E=energy();
            for(int i=0;i<N;i++) tabu[i]=0;
            for(int p=0;p<psize;p++){
                int j=(int)(rnd()%(unsigned)N);
                doflip(j);
                tabu[j]=it+tenure;
            }
            E=energy();
            it++; lastimp=it; restarts++;
            offer(E);
        }
    }
    fprintf(stderr,"bestE=%lld restarts=%lld iters=%lld\n",bestE,restarts,it);
    return 0;
}

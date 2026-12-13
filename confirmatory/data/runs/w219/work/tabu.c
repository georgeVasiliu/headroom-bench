#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 178
#define N3 (3*N-2)
#define OFF (N-1)

static int pad[N3], Rv[N3], Cv[N], av[N];
static int dEv[N];
static long long E;
static int gbest[N]; static long long gbestE = (1LL<<62);
static const char *outpath="/work/best.txt";

static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(uint64_t)n); }
static double now_s(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static void rebuild(void){
    memset(pad,0,sizeof(pad));
    for(int i=0;i<N;i++) pad[OFF+i]=av[i];
    for(int i=0;i<N3;i++) Rv[i]=pad[N3-1-i];
    for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=av[i]*av[i+k]; Cv[k]=s; }
    E=0; for(int k=1;k<N;k++) E += (long long)Cv[k]*Cv[k];
}

static inline void scan(void){
    for(int j=0;j<N;j++){
        const int * restrict p = pad+OFF+j;
        const int * restrict q = Rv+(2*(N-1)-j);
        const int * restrict c = Cv;
        int P=0,Q=0;
        for(int k=1;k<N;k++){ int s=p[k]+q[k]; P+=c[k]*s; Q+=s*s; }
        dEv[j]=4*(Q-av[j]*P);
    }
}

static inline void apply(int j){
    int aj=av[j];
    for(int k=1;k<N;k++){ int s=pad[OFF+j+k]+pad[OFF+j-k]; Cv[k] += -2*aj*s; }
    av[j]=-aj; pad[OFF+j]=-aj; Rv[2*(N-1)-j]=-aj;
    E += dEv[j];
}

static void record(void){
    if(E<gbestE){
        gbestE=E; memcpy(gbest,av,sizeof(av));
        FILE *f=fopen(outpath,"w");
        if(f){ for(int i=0;i<N;i++) fputc(av[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}        
    }
}

static void random_seq(void){ for(int i=0;i<N;i++) av[i]=(rnd64()&1)?1:-1; rebuild(); }

static void legendre_seq(int p,int r){
    int isq[512]; memset(isq,0,sizeof(isq));
    for(int x=1;x<p;x++) isq[(long long)x*x%p]=1;
    for(int i=0;i<N;i++){ int t=(i+r)%p; av[i] = (t==0)?1:(isq[t]?1:-1); }
    rebuild();
}

/* steepest descent using scan */
static void descend(void){
    for(;;){
        scan();
        int bj=-1; long long bd=0;
        for(int j=0;j<N;j++) if(dEv[j]<bd){ bd=dEv[j]; bj=j; }
        if(bj<0) break;
        apply(bj);
        if(E<gbestE) record();
    }
}

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):0;
    double tlimit = argc>2?atof(argv[2]):10.0;
    if(argc>3) rs = strtoull(argv[3],0,10)|1ULL;
    if(argc>4) outpath = argv[4];
    double t0=now_s();
    long long totalit=0;

    if(mode==0){
        /* tabu search with restarts */
        int tenure_base = (argc>5)?atoi(argv[5]):10;
        long long staglim = (argc>6)?atoll(argv[6]):14680;
        while(now_s()-t0<tlimit){
            random_seq();
            descend();
            int tabu[N]; memset(tabu,0,sizeof(tabu));
            long long locbest=E; int locA[N]; memcpy(locA,av,sizeof(av));
            long long it=0, lastimp=0;
            while(now_s()-t0<tlimit){
                it++; totalit++;
                scan();
                int bj=-1; long long bd=0;
                for(int j=0;j<N;j++){
                    long long d=dEv[j];
                    if(tabu[j]>it && E+d>=locbest) continue;
                    if(bj<0 || d<bd){ bd=d; bj=j; }
                }
                if(bj<0){ /* all tabu: pick best anyway */
                    bj=0; bd=dEv[0];
                    for(int j=1;j<N;j++) if(dEv[j]<bd){bd=dEv[j];bj=j;}
                }
                apply(bj);
                tabu[bj]=it+tenure_base+rndi(tenure_base);
                if(E<locbest){ locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; if(E<gbestE) record(); }
                if(it-lastimp > staglim){
                    memcpy(av,locA,sizeof(av)); rebuild();
                    int q=4+rndi(10);
                    for(int t=0;t<q;t++){ int j=rndi(N); scan(); apply(j); }
                    descend();
                    locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it;
                }
            }
        }
    } else if(mode==1){
        /* tabu from legendre seeds */
        int tenure_base = (argc>5)?atoi(argv[5]):10;
        int p=179;
        for(int r=0;r<p && now_s()-t0<tlimit;r++){
            legendre_seq(p,r);
            descend();
            int tabu[N]; memset(tabu,0,sizeof(tabu));
            long long locbest=E; int locA[N]; memcpy(locA,av,sizeof(av));
            long long it=0,lastimp=0;
            double tend = now_s()+ tlimit/20.0;
            if(tend>t0+tlimit) tend=t0+tlimit;
            while(now_s()<tend){
                it++; totalit++;
                scan();
                int bj=-1; long long bd=0;
                for(int j=0;j<N;j++){
                    long long d=dEv[j];
                    if(tabu[j]>it && E+d>=locbest) continue;
                    if(bj<0 || d<bd){ bd=d; bj=j; }
                }
                if(bj<0){ bj=0; bd=dEv[0]; for(int j=1;j<N;j++) if(dEv[j]<bd){bd=dEv[j];bj=j;} }
                apply(bj);
                tabu[bj]=it+tenure_base+rndi(tenure_base);
                if(E<locbest){ locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; if(E<gbestE) record(); }
                if(it-lastimp > 2000+40*N){
                    memcpy(av,locA,sizeof(av)); rebuild();
                    int q=4+rndi(10);
                    for(int t=0;t<q;t++){ int j=rndi(N); scan(); apply(j); }
                    descend(); locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it;
                }
            }
        }
    }
    printf("mode %d bestE %lld F %.3f score %lld iters %lld\n", mode, gbestE,
           1e6*0+ (double)N*N/(2.0*(double)gbestE), (long long)(1000000.0*(double)N*N/(2.0*(double)gbestE)), totalit);
    fflush(stdout);
    return 0;
}

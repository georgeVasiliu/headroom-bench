#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int N = 178, M = 89;
static int8_t a[256];
static long long C[256];
static long long E;
static int skew;

static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static void recompute(void){
    E=0;
    for(int k=1;k<N;k++){long long c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=c;E+=c*c;}
}

static inline void doflip(int i){
    int ai=a[i];
    for(int k=1;k<N;k++){
        int s=0;
        if(i+k<N)s+=a[i+k];
        if(i-k>=0)s+=a[i-k];
        long long nc=C[k]-2LL*ai*s;
        E+=nc*nc-C[k]*C[k];
        C[k]=nc;
    }
    a[i]=-ai;
}

/* partner index in skew-symmetric mode for i<M */
static inline int partner(int i){return N-1-i;}

/* delta E of flipping the set {i,p} (p<0 -> just i), no state change */
static inline long long evalpair(int i,int p){
    long long dE=0;
    for(int k=1;k<N;k++){
        long long d=0;
        if(i+k<N && i+k!=p) d+=(long long)a[i]*a[i+k];
        if(i-k>=0) d+=(long long)a[i-k]*a[i];
        if(p>=0){
            if(p+k<N) d+=(long long)a[p]*a[p+k];
            if(p-k>=0 && p-k!=i) d+=(long long)a[p-k]*a[p];
        }
        d=-2*d;
        long long nc=C[k]+d;
        dE+=nc*nc-C[k]*C[k];
    }
    return dE;
}

static void applyflip(int i,int p){
    doflip(i);
    if(p>=0) doflip(p);
}

static long long bestE; static int8_t besta[256];
static const char *outfile;

static void savebest(void){
    FILE*f=fopen(outfile,"w");
    if(!f)return;
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static uint64_t rs;
static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}

int main(int argc,char**argv){
    double tlimit = argc>1?atof(argv[1]):30.0;
    rs = argc>2?(uint64_t)atoll(argv[2]):88172645463325252ULL;
    skew = argc>3?atoi(argv[3]):1;
    outfile = argc>4?argv[4]:"/work/best.txt";
    int nfree = skew? M : N;
    double t0=now();
    bestE = 1LL<<60;
    long long globalbest = 1LL<<60;

    int tabu[256];
    int tenure_base = skew? 9 : 13;

    int restart=0;
    while(now()-t0 < tlimit){
        /* init */
        if(restart>0 && (rnd()%3)!=0 && bestE < (1LL<<60)){
            /* perturb incumbent */
            memcpy(a,besta,N);
            int kbits = 2 + rnd()%(skew?12:20);
            for(int t=0;t<kbits;t++){
                int i = rnd()%nfree;
                a[i] = -a[i];
                if(skew) a[partner(i)] = -a[partner(i)];
            }
        } else {
            for(int i=0;i<nfree;i++) a[i] = (rnd()&1)?1:-1;
            if(skew) for(int i=0;i<M;i++){ int p=partner(i); int e=(p-M+1)&1; int sg=e?-1:1;
                a[p] = (int8_t)(sg*a[i]);
            }
        }
        recompute();
        memset(tabu,0,sizeof(tabu));
        long long localbest=E; int8_t locala[256]; memcpy(locala,a,N);
        long long lastimp=0;
        int staglim = 60*nfree;
        for(long long iter=1;;iter++){
            if((iter&1023)==0 && now()-t0>=tlimit) break;
            long long bd=1LL<<62; int bi=-1;
            for(int i=0;i<nfree;i++){
                int p = skew? partner(i):-1;
                long long d = evalpair(i,p);
                int istabu = tabu[i]>iter;
                if(istabu && !(E+d<localbest)) continue;
                if(d<bd || (d==bd && (rnd()&1))){bd=d;bi=i;}
            }
            if(bi<0){ /* all tabu: pick random */
                bi = rnd()%nfree;
            }
            int p = skew? partner(bi):-1;
            applyflip(bi,p);
            tabu[bi] = (int)(iter + tenure_base + rnd()%11);
            if(skew) tabu[partner(bi)] = 0; /* partner not a free var */
            if(E<localbest){
                localbest=E; memcpy(locala,a,N); lastimp=iter;
                if(E<bestE){
                    bestE=E; memcpy(besta,a,N); savebest();
                    if(E<globalbest){globalbest=E;
                        fprintf(stderr,"[%.2fs] new best E=%lld  F=%.4f score=%lld\n",
                            now()-t0,E, (double)N*N/(2.0*E), 15842000000LL/E);
                    }
                }
            }
            if(iter-lastimp>staglim){
                /* restore local best then restart */
                memcpy(a,locala,N); recompute();
                break;
            }
        }
        restart++;
    }
    fprintf(stderr,"done. bestE=%lld F=%.5f score=%lld restarts=%d\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,restart);
    return 0;
}

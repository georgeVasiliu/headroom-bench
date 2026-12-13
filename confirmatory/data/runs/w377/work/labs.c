#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int n = 178;
static int A[600];
static int C[400];
static long long bestE;
static int bestA[400];
static unsigned long long rng_state;
static const char *BESTPATH="best.txt";

static inline unsigned long long xr(void){
    unsigned long long x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    rng_state = x;
    return x;
}
static inline int rnd(int m){ return (int)(xr() % (unsigned long long)m); }

static void recompute(int *Ap){
    for (int k=1;k<n;k++){
        int c=0;
        for (int i=0;i+k<n;i++) c += Ap[i]*Ap[i+k];
        C[k]=c;
    }
}
static long long energy(void){
    long long E=0; for(int k=1;k<n;k++) E += (long long)C[k]*C[k]; return E;
}
static void write_sol(const char *path){
    FILE *f=fopen(path,"w");
    for (int i=0;i<n;i++) fputc(bestA[i]>0?'+':'-', f);
    fputc('\n', f); fclose(f);
}
static int load_sol(const char *path,int *out){
    FILE *f=fopen(path,"r"); if(!f) return 0;
    char buf[10000]; int len=fread(buf,1,sizeof(buf)-1,f); fclose(f); buf[len]=0;
    int cnt=0;
    for(int i=0;i<len;i++){ if(buf[i]=='+') out[cnt++]=1; else if(buf[i]=='-') out[cnt++]=-1; }
    return cnt==n;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 5.0;
    rng_state = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if (rng_state==0) rng_state=12345;
    const char *inpath = argc>3? argv[3] : BESTPATH;
    int *Ap = A + n;
    if (!load_sol(inpath, Ap)){
        for (int i=0;i<n;i++) Ap[i]=(rnd(2)?1:-1);
    }
    recompute(Ap);
    bestE=energy(); for(int i=0;i<n;i++) bestA[i]=Ap[i];

    int tabu[400];
    for (int i=0;i<n;i++) tabu[i]=0;
    long long iter=0, lastImp=0;
    int tenureBase = 10;
    int stuckLimit = 30000;
    long long E=bestE;
    clock_t t0=clock();
    while(1){
        if ((iter & 255)==0){
            if ((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
        }
        long long bestdE=0, bestTabuAsp=0; int bestj=-1,bestTabuJ=-1;
        for (int j=0;j<n;j++){
            int aj=Ap[j];
            long long de=0;
            for (int k=1;k<n;k++){
                int s = Ap[j+k]+Ap[j-k];
                int dc = -2*aj*s;
                de += 2LL*C[k]*dc + (long long)dc*dc;
            }
            if (tabu[j] > iter){
                if (E+de < bestE && (bestTabuJ<0 || de<bestTabuAsp)){ bestTabuAsp=de; bestTabuJ=j; }
            } else {
                if (bestj<0 || de<bestdE){ bestdE=de; bestj=j; }
            }
        }
        int j;
        if (bestTabuJ>=0 && (bestj<0 || bestTabuAsp<bestdE)) j=bestTabuJ;
        else if (bestj>=0) j=bestj;
        else j=rnd(n);
        int aj=Ap[j];
        for (int k=1;k<n;k++){ int s=Ap[j+k]+Ap[j-k]; C[k]+=-2*aj*s; }
        Ap[j]=-aj;
        E=energy();
        tabu[j]=(int)(iter+tenureBase+rnd(8));
        iter++;
        if (E<bestE){
            bestE=E; lastImp=iter;
            for(int i=0;i<n;i++) bestA[i]=Ap[i];
            write_sol(BESTPATH);
            fprintf(stderr,"iter %lld E %lld score %lld\n",iter,bestE,15842000000LL/bestE);
            fflush(stderr);
        }
        if (iter-lastImp > stuckLimit){
            // perturb from best
            for(int i=0;i<n;i++) Ap[i]=bestA[i];
            int kicks = 6 + rnd(n/4);
            for(int t=0;t<kicks;t++){ int p=rnd(n); Ap[p]=-Ap[p]; }
            recompute(Ap);
            E=energy();
            for(int i=0;i<n;i++) tabu[i]=0;
            lastImp=iter;
        }
    }
    if (bestE<=energy() || 1){ /* bestA already saved */ }
    write_sol(BESTPATH);
    printf("bestE %lld score %lld\n", bestE, 15842000000LL/bestE);
    return 0;
}

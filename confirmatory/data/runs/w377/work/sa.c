#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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
    return rng_state = x;
}
static inline int rnd(int m){ return (int)(xr() % (unsigned long long)m); }
static inline double rnd01(void){ return (xr() >> 11) * (1.0/9007199254740992.0); }

static void recompute(int *Ap){
    for (int k=1;k<n;k++){ int c=0; for (int i=0;i+k<n;i++) c+=Ap[i]*Ap[i+k]; C[k]=c; }
}
static long long energy(void){ long long E=0; for(int k=1;k<n;k++) E+=(long long)C[k]*C[k]; return E; }
static void write_sol(const char *path){
    FILE *f=fopen(path,"w"); for(int i=0;i<n;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int load_sol(const char *path,int *out){
    FILE *f=fopen(path,"r"); if(!f) return 0;
    char buf[10000]; int len=fread(buf,1,sizeof(buf)-1,f); fclose(f); buf[len]=0;
    int cnt=0; for(int i=0;i<len;i++){ if(buf[i]=='+') out[cnt++]=1; else if(buf[i]=='-') out[cnt++]=-1; }
    return cnt==n;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 5.0;
    rng_state = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if (rng_state==0) rng_state=12345;
    const char *inpath = argc>3? argv[3] : BESTPATH;
    int *Ap=A+n;
    if(!load_sol(inpath,Ap)) for(int i=0;i<n;i++) Ap[i]=(rnd(2)?1:-1);
    recompute(Ap);
    bestE=energy(); for(int i=0;i<n;i++) bestA[i]=Ap[i];
    long long E=bestE;

    // SA with reheat cycles
    clock_t t0=clock();
    long long totalSteps=0;
    double T0=12.0, T1=0.15;
    long long cycleSteps = 400000; // steps per cooling cycle
    double T=T0;
    long long cyc=0;
    while(1){
        if((totalSteps & 1023)==0){
            if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
        }
        int j=rnd(n);
        int aj=Ap[j];
        long long de=0;
        for(int k=1;k<n;k++){
            int s=Ap[j+k]+Ap[j-k];
            int dc=-2*aj*s;
            de += 2LL*C[k]*dc + (long long)dc*dc;
        }
        int accept = (de<=0);
        if(!accept){
            double p = exp(-(double)de / T);
            if(rnd01() < p) accept=1;
        }
        if(accept){
            for(int k=1;k<n;k++){ int s=Ap[j+k]+Ap[j-k]; C[k]+=-2*aj*s; }
            Ap[j]=-aj; E+=de;
            if(E<bestE){
                bestE=E; for(int i=0;i<n;i++) bestA[i]=Ap[i]; write_sol(BESTPATH);
                fprintf(stderr,"step %lld E %lld score %lld\n",totalSteps,bestE,15842000000LL/bestE); fflush(stderr);
            }
        }
        totalSteps++;
        // cooling within cycle
        cyc++;
        if(cyc>=cycleSteps){
            cyc=0;
            // restart from best with perturbation
            for(int i=0;i<n;i++) Ap[i]=bestA[i];
            int kicks=4+rnd(n/6);
            for(int t=0;t<kicks;t++){ int p=rnd(n); Ap[p]=-Ap[p]; }
            recompute(Ap); E=energy();
        }
        T = T0 * pow(T1/T0, (double)cyc/(double)cycleSteps);
    }
    write_sol(BESTPATH);
    printf("bestE %lld score %lld steps %lld\n",bestE,15842000000LL/bestE,totalSteps);
    return 0;
}

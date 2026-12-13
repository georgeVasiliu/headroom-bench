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
    return rng_state = x;
}
static inline int rnd(int m){ return (int)(xr() % (unsigned long long)m); }

static void recompute(int *Ap){
    for (int k=1;k<n;k++){ int c=0; for (int i=0;i+k<n;i++) c+=Ap[i]*Ap[i+k]; C[k]=c; }
}
static long long energy(void){ long long E=0; for(int k=1;k<n;k++) E+=(long long)C[k]*C[k]; return E; }
static void write_sol(const char *path){
    FILE *f=fopen(path,"w"); for(int i=0;i<n;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 5.0;
    rng_state = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    int tmin = argc>3? atoi(argv[3]) : 10;
    int tmax = argc>4? atoi(argv[4]) : 20;
    if (rng_state==0) rng_state=12345;
    int *Ap=A+n;
    bestE=1LL<<60;
    { FILE *f=fopen(BESTPATH,"r"); if(f){ char b[10000]; int len=fread(b,1,sizeof(b)-1,f); fclose(f); b[len]=0; int cnt=0; int tmp[400];
        for(int i=0;i<len;i++){ if(b[i]=='+')tmp[cnt++]=1; else if(b[i]=='-')tmp[cnt++]=-1; }
        if(cnt==n){ for(int i=0;i<n;i++)Ap[i]=tmp[i]; recompute(Ap); long long e=energy(); if(e<bestE){bestE=e; for(int i=0;i<n;i++)bestA[i]=tmp[i];} } } }
    clock_t t0=clock();
    int runs=0;
    while(1){
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
        runs++;
        for(int i=0;i<n;i++) Ap[i]=(rnd(2)?1:-1);
        recompute(Ap);
        long long E=energy();
        if(E<bestE){bestE=E;for(int i=0;i<n;i++)bestA[i]=Ap[i];write_sol(BESTPATH);}
        int tabu[400]; for(int i=0;i<n;i++) tabu[i]=0;
        long long iter=0,lastImp=0,runBest=E;
        int stuckLimit = argc>5? atoi(argv[5]) : 20000;
        while(1){
            if((iter&255)==0){
                if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) goto done;
            }
            long long bestdE=0,bestTabuAsp=0; int bestj=-1,bestTabuJ=-1;
            for(int j=0;j<n;j++){
                int aj=Ap[j]; long long de=0;
                for(int k=1;k<n;k++){ int s=Ap[j+k]+Ap[j-k]; int dc=-2*aj*s; de+=2LL*C[k]*dc+(long long)dc*dc; }
                if(tabu[j]>iter){ if(E+de<bestE && (bestTabuJ<0||de<bestTabuAsp)){bestTabuAsp=de;bestTabuJ=j;} }
                else { if(bestj<0||de<bestdE){bestdE=de;bestj=j;} }
            }
            int j;
            if(bestTabuJ>=0 && (bestj<0||bestTabuAsp<bestdE)) j=bestTabuJ;
            else if(bestj>=0) j=bestj; else j=rnd(n);
            int aj=Ap[j];
            for(int k=1;k<n;k++){ int s=Ap[j+k]+Ap[j-k]; C[k]+=-2*aj*s; }
            Ap[j]=-aj; E=energy();
            tabu[j]=(int)(iter+tmin+rnd(tmax-tmin+1));
            iter++;
            if(E<runBest){ runBest=E; lastImp=iter;
                if(E<bestE){ bestE=E; for(int i=0;i<n;i++)bestA[i]=Ap[i]; write_sol(BESTPATH); fprintf(stderr,"  IMPROVE iter %lld E %lld\n",iter,bestE); fflush(stderr);} 
            }
            if(iter-lastImp>stuckLimit) break;
        }
        fprintf(stderr,"run %d runBest %lld global %lld\n",runs,runBest,bestE); fflush(stderr);
    }
done:
    write_sol(BESTPATH);
    printf("tenure %d-%d bestE %lld score %lld runs %d\n",tmin,tmax,bestE,15842000000LL/bestE,runs);
    return 0;
}

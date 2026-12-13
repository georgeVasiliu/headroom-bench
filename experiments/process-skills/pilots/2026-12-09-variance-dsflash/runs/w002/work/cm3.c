#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define N 650
static int primes[200],np=0,spf[N+1];
static int sg[700];
static int f[N+1];
static long long W[N+1];
static int bestf[N+1],bestsg[200];
static long long bestE;
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long evalE(void){
    long long s=1,e=W[1]; f[1]=1;
    for(int n=2;n<=N;n++){ f[n]=sg[spf[n]]*f[n/spf[n]]; s+=f[n]; e+=W[n]*s*s; }
    return e;
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):30.0;
    for(int i=2;i<=N;i++) if(!spf[i]){primes[np++]=i;for(int j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i;}
    for(int m=1;m<=N;m++) W[m]=N/m;
    bestE = 1LL<<60;
    clock_t t0=clock();
    int restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        restarts++;
        if(bestE < (1LL<<60) && (rnd()%4)){
            for(int i=0;i<np;i++) sg[primes[i]] = bestsg[i];
            int k = 1 + rnd()%25;
            for(int t=0;t<k;t++){int i=rnd()%np; sg[primes[i]]=-sg[primes[i]];}
        } else {
            for(int i=0;i<np;i++) sg[primes[i]] = (rnd()&1)?1:-1;
        }
        long long E=evalE();
        if(E<bestE){bestE=E; for(int i=0;i<np;i++) bestsg[i]=sg[primes[i]];}
        double T=200.0, cool=0.99993;
        int moves=150000;
        for(int t=0;t<moves;t++){
            int i = rnd()%np, p=primes[i];
            sg[p]=-sg[p];
            long long E2=evalE();
            long long d=E2-E;
            if(d<=0 || rndd() < exp(-(double)d/T)){ E=E2; if(E<bestE){bestE=E; for(int q=0;q<np;q++) bestsg[q]=sg[primes[q]];} }
            else sg[p]=-sg[p];
            T*=cool; if(T<0.03) T=0.03;
        }
        /* steepest descent from current best */
        for(int i=0;i<np;i++) sg[primes[i]]=bestsg[i];
        E=evalE();
        int improved=1;
        while(improved){
            improved=0;
            for(int i=0;i<np;i++){
                int p=primes[i]; sg[p]=-sg[p]; long long e2=evalE(); sg[p]=-sg[p];
                if(e2<E){ E=e2; sg[p]=-sg[p]; improved=1; }
            }
        }
        if(E<bestE){bestE=E; for(int i=0;i<np;i++) bestsg[i]=sg[primes[i]];}
    }
    for(int i=0;i<np;i++) sg[primes[i]]=bestsg[i];
    long long E=evalE();
    FILE*fp=fopen("cm_best.txt","w");
    for(int n=1;n<=N;n++) fputc(f[n]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
    FILE*fq=fopen("solution.txt","w");
    for(int n=1;n<=N;n++) fputc(f[n]>0?'+':'-',fq);
    fputc('\n',fq); fclose(fq);
    printf("cm best E=%lld restarts=%d\n",E,restarts);
    return 0;
}

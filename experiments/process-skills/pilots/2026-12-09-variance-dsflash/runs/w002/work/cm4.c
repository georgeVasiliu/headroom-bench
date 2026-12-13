#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define N 650
static int primes[200],np=0,spf[N+1];
static int sg[700],f[N+1],bestsg[200];
static long long W[N+1],bestE;
static unsigned long long rs=555555555555555ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long evalE(void){
    long long s=1,e=W[1]; f[1]=1;
    for(int n=2;n<=N;n++){ f[n]=sg[spf[n]]*f[n/spf[n]]; s+=f[n]; e+=W[n]*s*s; }
    return e;
}
static void save(long long E){
    FILE*fq=fopen("solution.txt","w");
    for(int n=1;n<=N;n++) fputc(f[n]>0?'+':'-',fq);
    fputc('\n',fq); fclose(fq);
}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):30.0;
    for(int i=2;i<=N;i++) if(!spf[i]){primes[np++]=i;for(int j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i;}
    for(int m=1;m<=N;m++) W[m]=N/m;
    /* read seed */
    char buf[4000]; FILE*fp=fopen(argc>2?argv[2]:"cm_best.txt","r"); int k=0; int x[N+1];
    if(fp){ size_t n=fread(buf,1,sizeof(buf)-1,fp); buf[n]=0; fclose(fp);
        for(size_t i=0;i<n;i++){ if(buf[i]=='+')x[++k]=1; else if(buf[i]=='-')x[++k]=-1; }
    }
    if(k!=N){ fprintf(stderr,"seed bad k=%d\n",k); return 1; }
    for(int i=0;i<np;i++) sg[primes[i]]=x[primes[i]];
    bestE=evalE(); for(int i=0;i<np;i++) bestsg[i]=sg[primes[i]];
    fprintf(stderr,"seed E=%lld\n",bestE);
    clock_t t0=clock(); long long tries=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        for(int i=0;i<np;i++) sg[primes[i]]=bestsg[i];
        int kk=1+(int)(rnd()%5);
        for(int t=0;t<kk;t++){int i=rnd()%np; sg[primes[i]]=-sg[primes[i]];}
        long long E=evalE();
        /* short SA */
        double T=30.0;
        for(int t=0;t<4000;t++){
            int i=rnd()%np,p=primes[i]; sg[p]=-sg[p];
            long long E2=evalE(); long long d=E2-E;
            if(d<=0||rndd()<exp(-(double)d/T)){E=E2;}
            else sg[p]=-sg[p];
            T*=0.999; if(T<0.2)T=0.2;
        }
        /* descent */
        int imp=1;
        while(imp){ imp=0;
            for(int i=0;i<np;i++){ int p=primes[i]; sg[p]=-sg[p]; long long e2=evalE(); sg[p]=-sg[p];
                if(e2<E){E=e2; sg[p]=-sg[p]; imp=1;} }
        }
        tries++;
        if(E<bestE){ bestE=E; for(int i=0;i<np;i++) bestsg[i]=sg[primes[i]]; evalE(); save(bestE); fprintf(stderr,"E=%lld tries=%lld\n",bestE,tries); }
    }
    for(int i=0;i<np;i++) sg[primes[i]]=bestsg[i];
    evalE(); save(bestE);
    printf("final E=%lld tries=%lld\n",bestE,tries);
    return 0;
}

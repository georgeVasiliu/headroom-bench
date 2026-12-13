#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int w[N+1];
static int primes[200], np=0;
static int sgn[200];
static int f[N+1];
static long long Ebest;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
    /* f[1..N] from prime signs */
    f[1]=1;
    static int spf[N+1];
    for(int n=2;n<=N;n++){
        int k=n; int val=1;
        for(int i=0;i<np;i++){ int p=primes[i]; if((long long)p*p>k) break;
            while(k%p==0){ k/=p; val*=sgn[i]; } }
        if(k>1){ /* k prime */ for(int i=0;i<np;i++) if(primes[i]==k){ val*=sgn[i]; break; } }
        f[n]=val;
    }
    long long t=0, E=0;
    for(int m=1;m<=N;m++){ t+=f[m]; E+= (long long)w[m]*t*t; }
    return E;
}
int main(int argc,char**argv){
    int iters=atoi(argv[1]); double T0=atof(argv[2]),T1=atof(argv[3]); rs=atoll(argv[4])*2654435761ULL+12345; if(!rs)rs=1;
    for(int m=1;m<=N;m++) w[m]=N/m;
    for(int n=2;n<=N;n++){ int p=1; for(int d=2;d*d<=n;d++) if(n%d==0){p=0;break;} if(p) primes[np++]=n; }
    printf("np=%d\n",np);
    int bf[N+1]; Ebest=1LL<<60;
    for(int r=0;r<10;r++){
        for(int i=0;i<np;i++) sgn[i]=(rnd()&1)?1:-1;
        long long E=evalE();
        double cool=pow(T1/T0,1.0/iters), T=T0;
        for(int it=0;it<iters;it++){
            int i=(int)(rnd()%(unsigned)np); sgn[i]=-sgn[i];
            long long E2=evalE();
            long long d=E2-E;
            if(d<=0||urand()<exp(-(double)d/T)) E=E2; else sgn[i]=-sgn[i];
            T*=cool;
        }
        if(E<Ebest){Ebest=E; memcpy(bf,f,sizeof f); printf("r%d E=%lld\n",r,Ebest); }
    }
    FILE*out=fopen("/work/cm.txt","w");
    for(int m=1;m<=N;m++) fputc(bf[m]==1?'+':'-',out);
    fputc('\n',out); fclose(out);
    printf("best %lld\n",Ebest);
    return 0;
}

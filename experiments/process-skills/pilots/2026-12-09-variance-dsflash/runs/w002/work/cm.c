#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
int primes[200], np=0, spf[N+1];
int sign[700];      /* sign per prime value */
int f[N+1]; long long W[N+1];
long long F[N+1];
int bestsig[200]; long long bestE = -1; int bestf[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}

long long evalE(){
    f[1]=1;
    for(int n=2;n<=N;n++) f[n]=sign[spf[n]]*f[n/spf[n]];
    long long s=0,e=0;
    for(int m=1;m<=N;m++){s+=f[m];e+=W[m]*s*s;}
    return e;
}
int main(int argc,char**argv){
    for(int i=2;i<=N;i++) if(!spf[i]){ primes[np++]=i; for(int j=i;j<=N;j+=i) if(!spf[j]) spf[j]=i; }
    for(int m=1;m<=N;m++) W[m]=N/m;
    fprintf(stderr,"np=%d\n",np);
    int iters = argc>1?atoi(argv[1]):2000;
    long long startbest=-1;
    for(int it=0;it<iters;it++){
        for(int i=0;i<np;i++) sign[primes[i]] = (rnd()&1)?1:-1;
        long long E=evalE(); fprintf(stderr,"it %d start E=%lld\n",it,E);
        /* hill climb with random perturbations */
        int stall=0;
        while(stall<400){
            /* find best flip */
            long long bd=0; int bi=-1;
            for(int i=0;i<np;i++){
                int p=primes[i]; sign[p]=-sign[p]; long long e2=evalE(); sign[p]=-sign[p];
                if(e2-E<bd){bd=e2-E;bi=i;}
            }
            if(bi>=0){ sign[primes[bi]]=-sign[primes[bi]]; E+=bd; stall=0; }
            else { /* perturb */
                int k=1+(int)(rnd()%3);
                for(int t=0;t<k;t++){int i=rnd()%np; sign[primes[i]]=-sign[primes[i]];}
                E=evalE(); stall++;
            }
        }
        if(bestE<0||E<bestE){bestE=E; for(int n=1;n<=N;n++) bestf[n]=f[n]; fprintf(stderr,"iter %d E=%lld\n",it,E);
            FILE*fp=fopen("cm_best.txt","w"); for(int n=1;n<=N;n++) fputc(bestf[n]>0?'+':'-',fp); fputc('\n',fp); fclose(fp);
            fp=fopen("cm_best_E.txt","w"); fprintf(fp,"%lld\n",bestE); fclose(fp);}
    }
    printf("%lld\n",bestE);
    return 0;
}

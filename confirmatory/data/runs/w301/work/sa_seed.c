#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define N 178
static int a[N],C[N],D[N];
static long long E,bestE;
static int besta[N];
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(xr()%(uint64_t)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static double cpu_now(void){return (double)clock()/CLOCKS_PER_SEC;}
static void compute_all(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static inline int kmax_of(int p){int r=N-1-p;return p>r?p:r;}
static inline int delta_into(int p,int*D){
    int ap=a[p];int m1=p,m2=N-1-p;int m=m1<m2?m1:m2;int de=0;
    for(int k=1;k<=m;k++){int s=a[p+k]+a[p-k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}
    if(m1<m2){for(int k=m1+1;k<=m2;k++){int s=a[p+k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}}
    else{for(int k=m2+1;k<=m1;k++){int s=a[p-k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}}
    return de;
}
static inline void apply_flip(int p,int de){int km=kmax_of(p);for(int k=1;k<=km;k++)C[k]+=D[k];a[p]=-a[p];E+=de;}
static void save_best(void){FILE*f=fopen("best_sa.txt","w");if(!f)return;for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void read_seed(const char* fn){
    FILE*f=fopen(fn,"rb");if(!f)return;int i=0,ch;
    while((ch=fgetc(f))!=EOF && i<N){if(ch=='+')a[i++]=1;else if(ch=='-')a[i++]=-1;}
    fclose(f);
}
static void steepest(void){
    for(;;){
        int bp=-1,bde=0;
        for(int p=0;p<N;p++){int de=delta_into(p,D);if(de<bde){bde=de;bp=p;}}
        if(bp<0)break;
        int de=delta_into(bp,D);apply_flip(bp,de);
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}
    }
}
int main(int argc,char**argv){
    double limit=argc>1?atof(argv[1]):30.0;
    unsigned seed=argc>2?(unsigned)strtoul(argv[2],0,10):1u;
    const char* sf=argc>3?argv[3]:NULL;
    double T0=argc>4?atof(argv[4]):8.0;
    rngstate=88172645463325252ULL^((uint64_t)seed*0x9E3779B97F4A7C15ULL+1);if(!rngstate)rngstate=1;
    bestE=1000000000000LL;double t0=cpu_now();long long iters=0;
    if(sf)read_seed(sf); else for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
    compute_all();
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}
    while(cpu_now()-t0<limit){
        double T=T0, alpha=0.9995;
        /* anneal */
        while(cpu_now()-t0<limit){
            for(int i=0;i<N;i++){
                int p=rndint(N);int de=delta_into(p,D);
                if(de<=0 || rndd()<exp(-(double)de/T)){
                    apply_flip(p,de);
                    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}
                }
                iters++;
            }
            T*=alpha;if(T<0.05)T=0.05;
            if((xr()%8000)==0)break;
        }
        steepest();
        /* reheat from best */
        memcpy(a,besta,sizeof(a));compute_all();
    }
    printf("BEST %lld iters %lld\n",bestE,iters);
    return 0;
}

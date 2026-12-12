#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define N 178
#define M 89
static int a[N], C[N], Dp[N], Dq[N];
static long long E, bestE;
static int besta[N];
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(xr()%(uint64_t)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static double cpu_now(void){return (double)clock()/CLOCKS_PER_SEC;}
static void build(void){for(int j=0;j<M;j++)a[177-j]=-a[j];}
static void compute_all(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static inline int kmax_of(int p){int r=N-1-p;return p>r?p:r;}
static inline int delta_into(int p,int*D){
    int ap=a[p];int m1=p,m2=N-1-p;int m=m1<m2?m1:m2;int de=0;
    for(int k=1;k<=m;k++){int s=a[p+k]+a[p-k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}
    if(m1<m2){for(int k=m1+1;k<=m2;k++){int s=a[p+k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}}
    else{for(int k=m2+1;k<=m1;k++){int s=a[p-k];int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;}}
    return de;
}
static inline int pair_delta(int j){
    int p=j,q=177-j;int de1=delta_into(p,Dp);a[p]=-a[p];int de2=delta_into(q,Dq);a[p]=-a[p];
    int kp=kmax_of(p),kq=kmax_of(q);int km=kp<kq?kp:kq;int cross=0;
    for(int k=1;k<=km;k++)cross+=Dp[k]*Dq[k];
    return de1+de2+2*cross;
}
static inline void pair_apply(int j,int tot){
    int p=j,q=177-j;int kp=kmax_of(p),kq=kmax_of(q);
    for(int k=1;k<=kp;k++)C[k]+=Dp[k];
    for(int k=1;k<=kq;k++)C[k]+=Dq[k];
    a[p]=-a[p];a[q]=-a[q];E+=tot;
}
static void save_best(void){FILE*f=fopen("best_anti.txt","w");if(!f)return;for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void read_seed(const char* fn){
    FILE*f=fopen(fn,"rb");if(!f)return;int i=0,ch;
    while((ch=fgetc(f))!=EOF && i<M){if(ch=='+')a[i++]=1;else if(ch=='-')a[i++]=-1;}
    fclose(f);
}
static int steepest(void){
    int flips=0;
    for(;;){
        int bestj=-1,bestde=0;
        for(int j=0;j<M;j++){int tot=pair_delta(j);if(tot<bestde){bestde=tot;bestj=j;}}
        if(bestj<0)break;
        int tot=pair_delta(bestj);pair_apply(bestj,tot);flips++;
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}
    }
    return flips;
}
int main(int argc,char**argv){
    int mode=argc>1?atoi(argv[1]):0;
    double limit=argc>2?atof(argv[2]):30.0;
    unsigned seed=argc>3?(unsigned)strtoul(argv[3],0,10):1u;
    const char* sf=argc>4?argv[4]:NULL;
    rngstate=88172645463325252ULL^((uint64_t)seed*0x9E3779B97F4A7C15ULL+1);if(!rngstate)rngstate=1;
    bestE=1000000000000LL;double t0=cpu_now();long long iters=0;
    if(mode==0){
        if(sf)read_seed(sf); else for(int j=0;j<M;j++)a[j]=(xr()&1)?1:-1;
        build();compute_all();
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}
        steepest();
        int since=0;
        while(cpu_now()-t0<limit){
            int kk=1+rndint(8);
            for(int t=0;t<kk;t++){int j=rndint(M);int de=pair_delta(j);pair_apply(j,de);}
            int nf=steepest();iters+=nf;
            if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();since=0;} else since++;
            if(since>2000){ /* restart from best with bigger kick */
                memcpy(a,besta,sizeof(a));compute_all();since=0;
            }
        }
    } else {
        if(sf)read_seed(sf); else for(int j=0;j<M;j++)a[j]=(xr()&1)?1:-1;
        build();compute_all();
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}
        while(cpu_now()-t0<limit){
            double T=8.0, alpha=0.9997;
            while(cpu_now()-t0<limit){
                for(int i=0;i<M;i++){
                    int j=rndint(M);int tot=pair_delta(j);
                    if(tot<=0 || rndd()<exp(-(double)tot/T)){pair_apply(j,tot);if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best();}}
                    iters++;
                }
                T*=alpha;if(T<0.02)T=0.02;
                if((xr()%5000)==0)break;
            }
            steepest();
            /* restart from best */
            memcpy(a,besta,sizeof(a));compute_all();
        }
    }
    printf("BEST %lld iters %lld\n",bestE,iters);
    return 0;
}

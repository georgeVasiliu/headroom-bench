#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define NO 179
#define M 90
static int a[NO], C[NO], Dp[NO], Dq[NO];
static long long E, bestE;
static int besta[NO];
static uint64_t rngstate=88172645463325252ULL;
static inline uint64_t xr(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(xr()%(uint64_t)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static double cpu_now(void){return (double)clock()/CLOCKS_PER_SEC;}
static void build(void){for(int j=0;j<89;j++)a[178-j]=((j&1)?-1:1)*a[j];}
static void compute_all(void){
    for(int k=1;k<NO;k++){int c=0;for(int i=0;i+k<NO;i++)c+=a[i]*a[i+k];C[k]=c;}
    E=0;for(int k=2;k<NO;k+=2)E+=(long long)C[k]*C[k];
}
static inline int kmax_of(int p){int r=NO-1-p;return p>r?p:r;}
static inline int delta_into_even(int p,int*D){
    int ap=a[p];int km=kmax_of(p);int de=0;
    for(int k=2;k<=km;k+=2){
        int s=0;
        if(p+k<NO)s+=a[p+k];
        if(p-k>=0)s+=a[p-k];
        int d=-2*ap*s;D[k]=d;de+=2*C[k]*d+d*d;
    }
    return de;
}
static inline void apply_even(int p,int de){int km=kmax_of(p);for(int k=2;k<=km;k+=2)C[k]+=Dp[k];a[p]=-a[p];E+=de;}
static inline int pair_delta(int j){
    int p=j,q=178-j;
    int de1=delta_into_even(p,Dp);a[p]=-a[p];
    int de2=delta_into_even(q,Dq);a[p]=-a[p];
    int kp=kmax_of(p),kq=kmax_of(q);int km=kp<kq?kp:kq;int cross=0;
    for(int k=2;k<=km;k+=2)cross+=Dp[k]*Dq[k];
    return de1+de2+2*cross;
}
static inline void pair_apply(int j,int tot){
    int p=j,q=178-j;int kp=kmax_of(p),kq=kmax_of(q);
    for(int k=2;k<=kp;k+=2)C[k]+=Dp[k];
    for(int k=2;k<=kq;k+=2)C[k]+=Dq[k];
    a[p]=-a[p];a[q]=-a[q];E+=tot;
}
static void save_skew(void){FILE*f=fopen("best_skewodd.txt","w");if(!f)return;for(int i=0;i<NO;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static int steepest(void){
    int flips=0;
    for(;;){
        int bj=-1,bde=0;
        for(int j=0;j<M;j++){
            int tot;
            if(j<89) tot=pair_delta(j);
            else { int de=delta_into_even(89,Dp); tot=de; }
            if(tot<bde){bde=tot;bj=j;}
        }
        if(bj<0)break;
        int tot;
        if(bj<89){ tot=pair_delta(bj); pair_apply(bj,tot); }
        else { tot=delta_into_even(89,Dp); apply_even(89,tot); }
        flips++;
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_skew();}
    }
    return flips;
}
int main(int argc,char**argv){
    int mode=argc>1?atoi(argv[1]):0;
    double limit=argc>2?atof(argv[2]):20.0;
    unsigned seed=argc>3?(unsigned)strtoul(argv[3],0,10):1u;
    rngstate=88172645463325252ULL^((uint64_t)seed*0x9E3779B97F4A7C15ULL+1);if(!rngstate)rngstate=1;
    bestE=1000000000000LL;double t0=cpu_now();long long iters=0;
    while(cpu_now()-t0<limit){
        for(int j=0;j<M;j++)a[j]=(xr()&1)?1:-1;
        build();compute_all();
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_skew();}
        steepest();
        if(mode==0){
            int since=0;
            while(cpu_now()-t0<limit){
                int kk=1+rndint(6);
                for(int t=0;t<kk;t++){
                    int j=rndint(M);
                    if(j<89){int de=pair_delta(j);pair_apply(j,de);}
                    else {int de=delta_into_even(89,Dp);apply_even(89,de);}
                }
                int nf=steepest();iters+=nf;
                if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_skew();since=0;} else since++;
                if(since>3000){memcpy(a,besta,sizeof(a));compute_all();since=0;}
            }
        } else {
            double T=6.0,alpha=0.9996;
            while(cpu_now()-t0<limit){
                for(int i=0;i<M;i++){
                    int j=rndint(M);int tot;
                    if(j<89)tot=pair_delta(j); else tot=delta_into_even(89,Dp);
                    if(tot<=0||rndd()<exp(-(double)tot/T)){
                        if(j<89)pair_apply(j,tot); else apply_even(89,tot);
                        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_skew();}
                    }
                    iters++;
                }
                T*=alpha;if(T<0.03)T=0.03;
                if((xr()%8000)==0)break;
            }
            steepest();
        }
    }
    /* evaluate all rotations and single deletions of best skew sequence */
    long long bestDel=1000000000000LL;int bestSol[178];int bestr=0,bestd=0;
    for(int r=0;r<NO;r++){
        int rot[NO];for(int i=0;i<NO;i++)rot[i]=besta[(i+r)%NO];
        for(int d=0;d<NO;d++){
            int b[178];int t=0;for(int i=0;i<NO;i++)if(i!=d)b[t++]=rot[i];
            long long ee=0;
            for(int k=1;k<178;k++){int c=0;for(int i=0;i+k<178;i++)c+=b[i]*b[i+k];ee+=(long long)c*c;}
            if(ee<bestDel){bestDel=ee;memcpy(bestSol,b,sizeof(bestSol));bestr=r;bestd=d;}
        }
    }
    FILE*f=fopen("best_odd.txt","w");if(f){for(int i=0;i<178;i++)fputc(bestSol[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
    printf("BEST_SKEW %lld BEST_DEL %lld r=%d d=%d iters %lld\n",bestE,bestDel,bestr,bestd,iters);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define N 178
#define M 89
static int a[N+2];
static int C[N+2];
static long long E;
static uint64_t rs=12345;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void compute_all(void){
    for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;}
    long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;
}
static long long fullE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static inline long long delta_skew(int i){
    int pi=i,pj=N+1-i,si=a[pi],sj=a[pj],d=pj-pi;long long de=0;
    for(int k=2;k<=N-2;k+=2){
        int bi=0,bj=0;
        if(pi-k>=1)bi+=a[pi-k]; if(pi+k<=N)bi+=a[pi+k];
        if(pj-k>=1)bj+=a[pj-k]; if(pj+k<=N)bj+=a[pj+k];
        int dC=-2*(si*bi+sj*bj)+((k==d)?4*si*sj:0);
        de+=2*(long long)C[k]*dC+(long long)dC*dC;
    }
    return de;
}
static inline void apply_skew(int i){
    int pi=i,pj=N+1-i,si=a[pi],sj=a[pj],d=pj-pi;
    for(int k=2;k<=N-2;k+=2){
        int bi=0,bj=0;
        if(pi-k>=1)bi+=a[pi-k]; if(pi+k<=N)bi+=a[pi+k];
        if(pj-k>=1)bj+=a[pj-k]; if(pj+k<=N)bj+=a[pj+k];
        int dC=-2*(si*bi+sj*bj)+((k==d)?4*si*sj:0);
        C[k]+=dC;
    }
    a[pi]=-si;a[pj]=-sj;
}
int main(){
    for(int i=1;i<=M;i++)a[i]=(xr()&1)?1:-1;
    for(int i=1;i<=M;i++)a[N+1-i]=((((N+1-i)-88)%2)==0?1:-1)*a[i];
    compute_all();
    printf("init E=%lld full=%lld\n",E,fullE());
    int oddnz=0; for(int k=1;k<N;k+=2) if(C[k]) oddnz++;
    printf("odd nonzero C: %d\n",oddnz);
    for(int t=0;t<5000;t++){
        int i=xr()%M+1;
        long long d=delta_skew(i);
        long long before=fullE();
        apply_skew(i);
        E+=d;
        long long after=fullE();
        if(after!=E||after-before!=d){printf("MISMATCH t=%d i=%d d=%lld pred=%lld real=%lld\n",t,i,d,E,after);return 1;}
        oddnz=0; for(int k=1;k<N;k+=2) if(C[k]) oddnz++;
        if(oddnz){printf("ODD C nonzero at t=%d\n",t);return 1;}
    }
    printf("all ok E=%lld\n",E);
    return 0;
}

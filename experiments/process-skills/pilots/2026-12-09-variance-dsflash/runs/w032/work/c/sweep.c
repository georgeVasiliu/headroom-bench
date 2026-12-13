#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 100
#define HBITS 22
#define HSZ (1u<<HBITS)
#define HMASK (HSZ-1)

typedef unsigned long long u64;
typedef long long i64;

static u64 *skey,*pkey;
static int *scnt,*pcnt;
static i64 A[N];
static int ds, dp;
static u64 rngstate;
static u64 xs(void){ u64 x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x; }
static inline u64 hsh(u64 x){ x+=0x9e3779b97f4a7c15ULL; x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL; x=(x^(x>>27))*0x94d049bb133111ebULL; return x^(x>>31); }

static inline void add_s(u64 k){ u64 h=hsh(k)&HMASK; while(scnt[h]){ if(skey[h]==k){scnt[h]++;return;} h=(h+1)&HMASK;} skey[h]=k;scnt[h]=1;ds++; }
static inline void rem_s(u64 k){ u64 h=hsh(k)&HMASK; while(1){ if(skey[h]==k&&scnt[h]){ if(--scnt[h]==0) ds--; return;} h=(h+1)&HMASK;} }
static inline void add_p(u64 k){ u64 h=hsh(k)&HMASK; while(pcnt[h]){ if(pkey[h]==k){pcnt[h]++;return;} h=(h+1)&HMASK;} pkey[h]=k;pcnt[h]=1;dp++; }
static inline void rem_p(u64 k){ u64 h=hsh(k)&HMASK; while(1){ if(pkey[h]==k&&pcnt[h]){ if(--pcnt[h]==0) dp--; return;} h=(h+1)&HMASK;} }

static void build(void){
    memset(scnt,0,HSZ*sizeof(int)); memset(pcnt,0,HSZ*sizeof(int));
    ds=0;dp=0;
    for(int i=0;i<N;i++) for(int j=i;j<N;j++){ add_s((u64)A[i]+(u64)A[j]); add_p((u64)A[i]*(u64)A[j]); }
}
static void write_best(const char*path){
    FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fprintf(f,"%lld\n",A[i]); fclose(f);
}
int main_anneal(int argc,char**argv){
    long long seed = argc>1?atoll(argv[1]):12345;
    double T0 = argc>2?atof(argv[2]):20.0;
    double T1 = argc>3?atof(argv[3]):0.02;
    long long iters = argc>4?atoll(argv[4]):20000000LL;
    long long Rmax = argc>5?atoll(argv[5]):3000;
    rngstate = seed*2654435761ULL+12345;
    skey=malloc(HSZ*sizeof(u64)); pkey=malloc(HSZ*sizeof(u64));
    scnt=malloc(HSZ*sizeof(int)); pcnt=malloc(HSZ*sizeof(int));
    // seed from file seed.txt
    FILE*fs=fopen("seed.txt","r");
    if(!fs){printf("no seed\n");return 1;}
    for(int i=0;i<N;i++) if(fscanf(fs,"%lld",&A[i])!=1){printf("bad seed\n");return 1;}
    fclose(fs);
    build();
    int best=ds+dp; int curtot=best;
    write_best("best_c.txt");
    printf("start %d %d total %d\n",ds,dp,best); fflush(stdout);
    for(long long it=0; it<iters; it++){
        double frac=(double)it/(double)iters;
        double T=T0*pow(T1/T0,frac);
        int i=(int)(xs()%(u64)N);
        i64 old=A[i]; i64 v;
        int mode=(int)(xs()%100);
        if(mode<25){ v=1+(i64)(xs()%(u64)Rmax); }
        else if(mode<35){ static const int D[12]={1,2,3,4,6,8,10,12,16,20,24,30}; i64 d=D[xs()%12]; v= (xs()&1)? old+d : old-d; }
        else if(mode<55){ static const int F[10]={2,3,4,5,6,8,9,12,16,25}; int f=F[xs()%10]; v=old*f; }
        else if(mode<75){ static const int F[10]={2,3,4,5,6,8,9,12,16,25}; int f=F[xs()%10]; if(old%f){continue;} v=old/f; }
        else if(mode<90){ int j=(int)(xs()%N); static const int F[8]={2,3,4,5,6,8,9,16}; int f=F[xs()%8]; v=A[j]*f; }
        else if(mode<95){ long long d=(long long)(xs()%(u64)(2*Rmax+1))-Rmax; v=old+d; }
        else { static const int SP[6]={2,3,5,7,11,13}; long long t=1; int m2=3+(int)(xs()%5); for(int q=0;q<m2;q++){ t*=SP[xs()%6]; if(t>200000) {t=1;} } v=t*(1+(long long)(xs()%3)); }
        if(v<1||v>1000000000LL) continue;
        int dup=0; for(int j=0;j<N;j++) if(A[j]==v){dup=1;break;}
        if(dup) continue;
        // remove old pairs
        for(int j=0;j<N;j++){ rem_s((u64)old+(u64)A[j]); rem_p((u64)old*(u64)A[j]); }
        // temporarily set A[i]=v ; note old pairs with itself removed already
        A[i]=v;
        for(int j=0;j<N;j++){ add_s((u64)v+(u64)A[j]); add_p((u64)v*(u64)A[j]); }
        int cur=ds+dp;
        int accept = (cur<=curtot) ;
        if(!accept){
            double d=(double)(cur-curtot);
            if(d<60 && (double)(xs()>>11)/9007199254740992.0 < exp(-d/T)) accept=1;
        }
        if(accept){
            curtot=cur;
            if(cur<best){ best=cur; write_best("best_c.txt"); if(1) {printf("it %lld total %d (%d+%d)\n",it,best,ds,dp); fflush(stdout);} }
        } else {
            // revert
            for(int j=0;j<N;j++){ rem_s((u64)v+(u64)A[j]); rem_p((u64)v*(u64)A[j]); }
            A[i]=old;
            for(int j=0;j<N;j++){ add_s((u64)old+(u64)A[j]); add_p((u64)old*(u64)A[j]); }
        }
    }
    printf("final best %d (%d+%d)\n",best,ds,dp);
    return 0;
}
int main(int argc,char**argv){
    rngstate=1;
    skey=malloc(HSZ*sizeof(u64)); pkey=malloc(HSZ*sizeof(u64));
    scnt=malloc(HSZ*sizeof(int)); pcnt=malloc(HSZ*sizeof(int));
    FILE*fs=fopen(argv[1],"r");
    for(int i=0;i<N;i++) if(fscanf(fs,"%lld",&A[i])!=1) return 1;
    fclose(fs);
    build();
    int best=ds+dp;
    printf("start %d %d total %d\n",ds,dp,best); fflush(stdout);
    int PL=0; static i64 pool[20000];
    for(int v=1;v<=1200;v++) pool[PL++]=v;
    for(int a=0;a<13;a++){ long long t=1; for(int b=0;b<8;b++){ t*=2; if(t>400000)break;
      for(int c=0;c<9;c++){ long long u=t; for(int d=0;d<7;d++){ u*=3; if(u>400000)break;
        for(int e=0;e<6;e++){ long long w=u; for(int f=0;f<5;f++){ w*=5; if(w>400000)break;
          for(int g=0;g<4;g++){ long long x=w; for(int h=0;h<4;h++){ x*=7; if(x>400000)break;
            if(PL<20000) pool[PL++]=x; }}}}}}}}
    for(int sweep=0;sweep<12;sweep++){
        int improved=0;
        for(int i=0;i<N;i++){
            i64 old=A[i]; int bestc=ds+dp; i64 bestv=old;
            for(int q=0;q<PL;q++){
                i64 v=pool[q]; if(v==old) continue;
                int dup=0; for(int j=0;j<N;j++) if(A[j]==v){dup=1;break;} if(dup) continue;
                for(int j=0;j<N;j++){ rem_s((u64)old+(u64)A[j]); rem_p((u64)old*(u64)A[j]); }
                A[i]=v;
                for(int j=0;j<N;j++){ add_s((u64)v+(u64)A[j]); add_p((u64)v*(u64)A[j]); }
                int cur=ds+dp;
                if(cur<bestc){ bestc=cur; bestv=v; }
                for(int j=0;j<N;j++){ rem_s((u64)v+(u64)A[j]); rem_p((u64)v*(u64)A[j]); }
                A[i]=old;
                for(int j=0;j<N;j++){ add_s((u64)old+(u64)A[j]); add_p((u64)old*(u64)A[j]); }
            }
            if(bestv!=old){
                for(int j=0;j<N;j++){ rem_s((u64)old+(u64)A[j]); rem_p((u64)old*(u64)A[j]); }
                A[i]=bestv;
                for(int j=0;j<N;j++){ add_s((u64)bestv+(u64)A[j]); add_p((u64)bestv*(u64)A[j]); }
                improved=1;
            }
        }
        int cur=ds+dp;
        printf("sweep %d total %d (%d+%d)\n",sweep,cur,ds,dp); fflush(stdout);
        if(cur<best){best=cur; write_best("best_s.txt");}
        if(!improved) break;
    }
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define N1 179

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }
static inline double rnd01(void){ return (double)(nx()>>11)*(1.0/9007199254740992.0); }

static int a[N], C[N]; static long long E;
static int A1[N1], C1[N1]; static long long E1;

static long long evalE(int*arr,int n){
    long long e=0;
    for(int k=1;k<n;k++){ int c=0; for(int i=0;i<n-k;i++) c+=arr[i]*arr[i+k]; e+=(long long)c*c; }
    return e;
}
static inline long long flipg(int*arr,int*Cc,int n,int j){
    long long d=0; int aj=arr[j];
    for(int k=1;k<n;k++){
        int s=0;
        if(j-k>=0) s+=arr[j-k];
        if(j+k<n) s+=arr[j+k];
        int dc=-2*aj*s;
        d += 2LL*Cc[k]*dc + (long long)dc*dc;
        Cc[k]+=dc;
    }
    arr[j]=-aj;
    return d;
}

/* free variables p=0..89. In the 179-length skew-symmetric sequence:
   a[p] with partner 178-p (p<89), center p=89.
   relation: a[178-p] = (-1)^(p+1) a[p]  (0-based) */
static void build179(void){
    for(int p=0;p<=89;p++){
        int v = A1[p];
        if(p<89) A1[178-p] = ((p+1)&1)? -v : v;
    }
    E1 = evalE(A1,N1);
}

static int bestA[N]; static long long bestE;

static void savebest(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void tryOffer(int*arr,int n){
    long long e=evalE(arr,N);
    if(e<bestE){ bestE=e; memcpy(bestA,arr,sizeof(bestA)); }
}

static void sa179(double T0,double Tf,long iters){
    for(int p=0;p<=89;p++) A1[p]=(nx()&1)?1:-1;
    build179();
    double lr=log(Tf/T0);
    for(long it=0;it<iters;it++){
        double T=T0*exp(lr*(double)it/(double)iters);
        int p=(int)(r32()%90);
        long long d=flipg(A1,C1,N1,p);
        if(p<89) d+=flipg(A1,C1,N1,178-p);
        int keep;
        if(d<=0) keep=1; else keep=(rnd01()<exp(-(double)d/T));
        if(keep) E1+=d;
        else { flipg(A1,C1,N1,p); if(p<89) flipg(A1,C1,N1,178-p); }
    }
    /* enumerate deletions */
    for(int drop=0;drop<N1;drop++){
        int t[N1-1]; int m=0;
        for(int i=0;i<N1;i++) if(i!=drop) t[m++]=A1[i];
        tryOffer(t,N);
    }
}

/* SA directly on the truncated 178 objective, over 90 free bits */
static void sa178(double T0,double Tf,long iters){
    /* init from A1's free bits (may be set) */
    for(int p=0;p<=89;p++){ a[p]=A1[p]; if(p>=1&&p<=88) a[178-p]=((p+1)&1)?-A1[p]:A1[p]; }
    E=evalE(a,N);
    double lr=log(Tf/T0);
    for(long it=0;it<iters;it++){
        double T=T0*exp(lr*(double)it/(double)iters);
        int p=(int)(r32()%90);
        long long d=flipg(a,C,N,p);
        int q = (p>=1&&p<=88)? 178-p : -1;
        if(q>=0) d+=flipg(a,C,N,q);
        int keep;
        if(d<=0) keep=1; else keep=(rnd01()<exp(-(double)d/T));
        if(keep){ E+=d; if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(bestA));} }
        else { flipg(a,C,N,p); if(q>=0) flipg(a,C,N,q); }
    }
    tryOffer(a,N);
}

int main(int argc,char**argv){
    rs=88172645463325252ULL;
    if(argc>1) rs^=(unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim=argc>2?atof(argv[2]):10.0;
    double T0=argc>3?atof(argv[3]):20.0;
    double Tf=argc>4?atof(argv[4]):0.2;
    long iters=argc>5?atol(argv[5]):3000000;
    const char*out = argc>6?argv[6]:"skew_best.txt";
    bestE=1LL<<60;
    clock_t t0=clock(); int cyc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        sa179(T0,Tf,iters);
        cyc++;
        printf("cyc %d bestE=%lld score=%lld\n",cyc,bestE,15842000000LL/bestE); fflush(stdout);
        savebest(out);
    }
    printf("FINAL179 bestE=%lld score=%lld\n",bestE,15842000000LL/bestE);
    savebest(out);
    return 0;
}

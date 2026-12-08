#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define N 178
#define M (2*N)

static int b[3*N+8];
static int C[N];
static int CK[M+4];
static int dl[N+1];
static int sf[N+1];
static long long tabu[N+1];
static int best_a[N+1];
static long long bestE=(1LL<<60);
static unsigned long long rs;

static inline unsigned int xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static inline double ur(void){ return (xr()>>8)*(1.0/16777216.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void refreshCK(void){ CK[N]=0; for(int m=1;m<M;m++) CK[m]=C[m>N?m-N:N-m]; }
static void computeC(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=b[N+i]*b[N+i+k]; C[k]=c; }
    refreshCK();
}
static const char*GP="/work/best.txt";
static void saveBest(void){
    FILE*f=fopen(GP,"w"); if(!f) return;
    for(int i=1;i<=N;i++) fputc(b[N+i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void recordIfBest(long long e){
    if(e<bestE){ bestE=e; for(int i=1;i<=N;i++) best_a[i]=b[N+i]; saveBest();
        fprintf(stderr,"best E=%lld score=%lld\n", e, 15842000000LL/e); fflush(stderr); }
}
static void computeSfull(void){
    for(int i=1;i<=N;i++){
        const int *p=&b[N+1]; const int *q=&CK[N+1-i];
        int S=0; for(int j=0;j<N;j++) S+=q[j]*p[j];
        sf[i]=S;
    }
}
static void computeDeltas(void){
    const int c4=4*(N-1);
    computeSfull();
    for(int i=1;i<=N;i++){
        int base=N+i;
        int T=0; int lim=(i-1<N-i)?(i-1):(N-i);
        for(int k=1;k<=lim;k++) T+=b[base+k]*b[base-k];
        dl[i]=-4*b[base]*sf[i]+c4+8*T;
    }
}
static void flip(int i){
    int base=N+i; int ai=b[base];
    for(int k=1;k<N;k++){
        int dk=-2*ai*(b[base+k]+b[base-k]);
        C[k]+=dk; CK[N-k]=C[k]; CK[N+k]=C[k];
    }
    b[base]=-ai;
}
static void steepest(void){
    for(;;){
        computeDeltas();
        int bi=-1,bd=0;
        for(int i=1;i<=N;i++) if(dl[i]<bd){bd=dl[i];bi=i;}
        if(bi<0) break;
        flip(bi);
    }
}
static void randInit(void){ for(int i=1;i<=N;i++) b[N+i]=(xr()&1)?1:-1; computeC(); }
static int loadBest(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return 0;
    int i=1,c,n=0;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){b[N+i]=1;i++;n++;} else if(c=='-'){b[N+i]=-1;i++;n++;} }
    fclose(f);
    if(n<N) return 0;
    for(int j=1;j<=N;j++) best_a[j]=b[N+j];
    computeC(); bestE=energy();
    return 1;
}
static void perturb(int k){
    for(int i=1;i<=N;i++) b[N+i]=best_a[i];
    for(int t=0;t<k;t++){ int i=1+(int)(xr()%N); b[N+i]=-b[N+i]; }
    computeC();
}

/* EO step */
static int idx[N+1]; static double wsum[N+1];
static double tau_eo;
static void eoStep(void){
    computeSfull();
    /* key = a_i*sf[i], higher = worse */
    int n=N;
    for(int i=1;i<=N;i++) idx[i]=i;
    /* insertion sort by key desc */
    int key[N+1];
    for(int i=1;i<=N;i++) key[i]=b[N+i]*sf[i];
    for(int a=2;a<=n;a++){
        int v=idx[a], kv=key[idx[a]]; int j=a-1;
        while(j>=1 && key[idx[j]]<kv){ idx[j+1]=idx[j]; j--; }
        idx[j+1]=v;
    }
    double cw=0; 
    for(int r=1;r<=n;r++){ cw+=pow((double)r,-tau_eo); wsum[r]=cw; }
    double u=ur()*cw; int lo=1,hi=n;
    while(lo<hi){ int mid=(lo+hi)>>1; if(wsum[mid]<u) lo=mid+1; else hi=mid; }
    flip(idx[lo]);
}

int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    rs=argc>2?strtoull(argv[2],0,10):1ULL; if(!rs) rs=123456789ULL;
    int kmax=argc>3?atoi(argv[3]):30;
    int rndfrac=argc>4?atoi(argv[4]):5;
    double tstart=now();
    int warm=loadBest("/work/best.txt");
    if(!warm){ randInit(); bestE=energy(); for(int j=1;j<=N;j++) best_a[j]=b[N+j]; saveBest(); }
    fprintf(stderr,"start E=%lld\n",bestE); fflush(stderr);
    long long desc=0;
    while(1){
        if(now()-tstart>=tlim) break;
        if((int)(xr()%100) < rndfrac) randInit();
        else {
            for(int i=1;i<=N;i++) b[N+i]=best_a[i];
            int k=1+(int)(xr()%(unsigned)kmax);
            for(int t=0;t<k;t++){ int i=1+(int)(xr()%N); b[N+i]=-b[N+i]; }
            computeC();
        }
        steepest();
        long long e=energy();
        desc++;
        if(e<bestE) recordIfBest(e);
    }
    fprintf(stderr,"descents=%lld final best E=%lld score=%lld\n",desc,bestE,15842000000LL/bestE);
    return 0;
}

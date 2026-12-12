#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178

static unsigned long long rs;
static inline unsigned long long nx(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned r32(void){ return (unsigned)(nx()>>32); }
static inline double rnd01(void){ return (double)(nx()>>11)*(1.0/9007199254740992.0); }

int a[N], C[N];
long long E;
static int bestA[N]; static long long bestE;

static long long computeE(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; C[k]=c; }
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e;
}
static inline long long flip(int j){
    long long d=0; int aj=a[j];
    for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=0) s+=a[j-k];
        if(j+k<N) s+=a[j+k];
        int dc=-2*aj*s;
        d += 2LL*C[k]*dc + (long long)dc*dc;
        C[k]+=dc;
    }
    a[j]=-aj;
    return d;
}
static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void load(const char*fn){
    FILE*f=fopen(fn,"rb"); if(!f){printf("no seed\n");exit(1);} 
    int i=0; int ch;
    while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+') bestA[i++]=1; else if(ch=='-') bestA[i++]=-1; }
    fclose(f);
    if(i!=N){printf("bad seed %d\n",i);exit(1);}
    memcpy(a,bestA,sizeof(a)); bestE=computeE();
    printf("seed E=%lld\n",bestE);
}

static void anneal(double T0,double Tf,long iters){
    double lr = log(Tf/T0);
    for(long it=0; it<iters; it++){
        double T = T0*exp(lr*(double)it/(double)iters);
        int j = (int)(r32()%N);
        long long d = flip(j);
        int keep;
        if(d<=0) keep=1;
        else keep = (rnd01() < exp(-(double)d/T));
        if(keep){ E+=d; if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); } }
        else { flip(j); }
    }
}

int main(int argc,char**argv){
    rs = 88172645463325252ULL;
    if(argc>1) rs ^= (unsigned long long)strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ULL;
    double tlim = argc>2? atof(argv[2]) : 10.0;
    double T0 = argc>3? atof(argv[3]) : 30.0;
    double Tf = argc>4? atof(argv[4]) : 0.3;
    long iters = argc>5? atol(argv[5]) : 2000000;
    load("constr_best.txt");
    clock_t t0=clock();
    long cyc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        /* start from best with a small kick */
        memcpy(a,bestA,sizeof(a)); E=computeE();
        int nk = 1 + (int)(r32()%8);
        for(int q=0;q<nk;q++){ int j=(int)(r32()%N); E+=flip(j); }
        anneal(T0,Tf,iters);
        cyc++;
        if((cyc%10)==0){ printf("cyc %ld bestE=%lld score=%lld\n",cyc,bestE,15842000000LL/bestE); fflush(stdout);}
    }
    save("hyb_best.txt");
    printf("FINAL bestE=%lld score=%lld\n",bestE,15842000000LL/bestE);
    return 0;
}

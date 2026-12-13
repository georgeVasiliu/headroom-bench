#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define N 178
#define OFF 200
#define TB 512
#define XMAX 20
static double exptab[XMAX*TB+2];
static int A[OFF+N+OFF+8];
static int C[N+2];
static long long E, bestE;
static int best_a[N+2];
static uint64_t rs;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

static void compute_all(void){
    for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=A[OFF+i]*A[OFF+i+k];C[k]=c;}
    long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;
}
static inline long long delta(int i){
    int si=A[OFF+i];
    const int*pl=&A[OFF+i-1];
    const int*pr=&A[OFF+i+1];
    long long de=0;
    for(int k=1;k<N;k++){
        int b=(*pl--)+(*pr++);
        de+=4*b*(b-si*C[k]);
    }
    return de;
}
static inline void apply(int i){
    int si=A[OFF+i];
    const int*pl=&A[OFF+i-1];
    const int*pr=&A[OFF+i+1];
    for(int k=1;k<N;k++){
        int b=(*pl--)+(*pr++);
        C[k]+=-2*si*b;
    }
    A[OFF+i]=-si;
}
static void save(const char*p){
    FILE*f=fopen(p,"w");
    for(int i=1;i<=N;i++)fputc(best_a[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}
static const char*outpath;
static void note(void){
    if(E<bestE){bestE=E;memcpy(best_a,A+OFF,sizeof(int)*(N+2));save(outpath);}
}
/* steepest descent to local optimum */
static void quench(void){
    for(int t=0;t<1000;t++){
        long long bd=0;int bi=-1;
        for(int i=1;i<=N;i++){long long d=delta(i); if(d<bd){bd=d;bi=i;}}
        if(bi<0)break;
        apply(bi);E+=bd;note();
    }
}

int main(int argc,char**argv){
    rs=strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull+99991;
    long long steps=atoll(argv[2]);
    outpath=argv[3];
    double T0=argc>4?atof(argv[4]):3.0;
    double T1=argc>5?atof(argv[5]):0.05;
    long long ep=argc>6?atoll(argv[6]):200000;
    int reheat=argc>7?atoi(argv[7]):1;
    bestE=1LL<<60;
    for(int i=0;i<=XMAX*TB;i++) exptab[i]=exp(-(double)i/(double)TB);
    memset(A,0,sizeof(A));
    for(int i=1;i<=N;i++)A[OFF+i]=(xr()&1)?1:-1;
    compute_all(); note();
    long long done=0;
    while(done<steps){
        long long L=ep; if(done+L>steps)L=steps-done;
        double beta=1.0/T0, fac=pow(T0/T1,1.0/(double)L);
        for(long long s=0;s<L;s++){
            beta*=fac;
            int i=(int)(xr()%N)+1;
            long long d=delta(i);
            int acc=0;
            if(d<=0) acc=1;
            else {
                double x=(double)d*beta;
                if(x<XMAX){ int idx=(int)(x*TB); if(urand()<exptab[idx]) acc=1; }
            }
            if(acc){ apply(i); E+=d; if(E<bestE) note(); }
        }
        done+=L;
        if(reheat){ /* restore best with perturbation */
            for(int i=1;i<=N;i++)A[OFF+i]=best_a[i];
            int nf=1+(int)(xr()%6);
            for(int t=0;t<nf;t++){int p=(int)(xr()%N)+1;A[OFF+p]=-A[OFF+p];}
            compute_all();
        } else { quench(); }
        fprintf(stderr,"steps=%lld bestE=%lld\n",done,bestE);
    }
    return 0;
}

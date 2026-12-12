#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef N
#define N 178
#endif
#define NN (3*N)
static int A[NN];
static int a[N];
static int C[N];
static long long E;
static int besta[N];
static long long bestE = 1LL<<60;
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd()%(unsigned long long)m); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void compute_all(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
    E=e;
}
static inline long long deltaE(int i){
    long long d=0; int ai=a[i]; int *Ap=A+N+i;
    for(int k=1;k<N;k++){ int s=Ap[k]+Ap[-k]; int dc=-2*ai*s; d+=(long long)dc*(2*C[k]+dc); }
    return d;
}
static inline void flip(int i){
    int ai=a[i]; int *Ap=A+N+i;
    for(int k=1;k<N;k++){ int s=Ap[k]+Ap[-k]; C[k]+=-2*ai*s; }
    a[i]=-ai; A[N+i]=-ai;
    long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k];
    E=e;
}
static void save_best(const char*path){
    FILE*f=fopen(path,"w"); if(!f) return;
    for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void record(const char*path){
    if(E<bestE){ bestE=E; for(int i=0;i<N;i++) besta[i]=a[i]; save_best(path);
        printf("E=%lld score=%lld\n",E,15842000000LL/E); fflush(stdout); }
}
typedef struct { long long d; int i; } P;
static int cmpp(const void*x,const void*y){
    long long d=((const P*)x)->d-((const P*)y)->d;
    return d<0?-1:(d>0?1:0);
}
static P D[N];
static double Hcum[N+1];

static void init_H(double tau){
    double s=0; for(int r=1;r<=N;r++){ s+=pow((double)r,-tau); Hcum[r]=s; }
}
static int sample_rank(void){
    double u=rndd()*Hcum[N];
    int lo=1,hi=N;
    while(lo<hi){ int mid=(lo+hi)>>1; if(Hcum[mid]<u) lo=mid+1; else hi=mid; }
    return lo;
}
/* steepest descent to local optimum */
static void descent(void){
    for(;;){
        int bi=-1; long long bd=0;
        for(int i=0;i<N;i++){ long long d=deltaE(i); if(d<bd){ bd=d; bi=i; } }
        if(bi<0) return;
        flip(bi);
        record("best.txt");
    }
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
    double tlimit = argc>2?atof(argv[2]):15.0;
    double tau = argc>3?atof(argv[3]):1.4;
    long long maxstag = argc>4?atoll(argv[4]):20000;
    rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
    /* try to load existing best as global best */
    {
        FILE*f=fopen("best.txt","r");
        if(f){ int i=0,ch; while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+'){a[i++]=1;} else if(ch=='-'){a[i++]=-1;} } fclose(f);
            if(i==N){ for(int j=0;j<N;j++){A[N+j]=a[j];besta[j]=a[j];} compute_all(); bestE=E; } }
    }
    init_H(tau);
    clock_t t0=clock();
    long long steps=0, restarts=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        restarts++;
        for(int i=0;i<N;i++){ a[i]=(rnd()&1)?1:-1; A[N+i]=a[i]; }
        compute_all();
        int stag=0;
        for(;;){
            for(int i=0;i<N;i++){ D[i].d=deltaE(i); D[i].i=i; }
            qsort(D,N,sizeof(P),cmpp);
            int r=sample_rank();
            flip(D[r-1].i);
            steps++;
            if(E<bestE){ record("best.txt"); stag=0; } else stag++;
            if(stag>maxstag) break;
            if((double)(clock()-t0)/CLOCKS_PER_SEC >= tlimit) break;
        }
        descent();
    }
    printf("done steps=%lld restarts=%lld bestE=%lld score=%lld\n",steps,restarts,bestE,15842000000LL/bestE);
    return 0;
}

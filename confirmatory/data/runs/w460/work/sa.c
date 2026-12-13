#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int kd[N+1];
static int S[N+1][N+1];      /* S[d][m], m=1..kd[d] */
static int x[N+1];
static long long Ecur;
/* per-i precomputed triples: (d, m0, kd[d]) */
static int tri_start[N+2];
static int tri[8000][3];
static int ntri;

static int ndiv[N+1];
static int divs[N+1][20];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void setup(void){
    int i,d,t=0;
    for(d=1;d<=N;d++){ kd[d]=N/d; for(i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(i=1;i<=N;i++){
        tri_start[i]=t;
        for(int q=0;q<ndiv[i];q++){ d=divs[i][q]; tri[t][0]=d; tri[t][1]=i/d; tri[t][2]=kd[d]; t++; }
    }
    tri_start[N+1]=t; ntri=t;
}

static long long fullE(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        int s=0;
        for(int m=1;m<=kd[d];m++){ s+=x[m*d]; S[d][m]=s; e+=(long long)s*s; }
    }
    return e;
}

static inline long long delta(int i){
    long long sumS=0; long long cnt=0;
    for(int q=tri_start[i];q<tri_start[i+1];q++){
        int d=tri[q][0], m0=tri[q][1], k=tri[q][2];
        for(int m=m0;m<=k;m++) sumS+=S[d][m];
        cnt += k-m0+1;
    }
    return -4LL*x[i]*sumS + 4LL*cnt;
}

static inline void apply(int i,long long de){
    int dl=-2*x[i];
    x[i]=-x[i];
    for(int q=tri_start[i];q<tri_start[i+1];q++){
        int d=tri[q][0], m0=tri[q][1], k=tri[q][2];
        for(int m=m0;m<=k;m++) S[d][m]+=dl;
    }
    Ecur+=de;
}

static void writebest(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    setup();
    long long tlimit = argc>1? atoll(argv[1]) : 10;   /* seconds */
    double T0 = argc>2? atof(argv[2]) : 8.0;
    double T1 = argc>3? atof(argv[3]) : 0.05;
    const char*out = argc>4? argv[4] : "best.txt";
    rs ^= (unsigned long long)(argc>5?atoll(argv[5]):12345)*2654435761ULL + 12345;

    long long bestE = (long long)4e18; int bestx[N+1];
    clock_t t0=clock();
    int restart=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        restart++;
        /* random init */
        for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
        Ecur = fullE();
        /* SA */
        long long sweeps = 60;
        double T=T0;
        double alpha = pow(T1/T0, 1.0/(double)sweeps);
        for(int s=0;s<sweeps;s++){
            for(int q=0;q<N;q++){
                int i = 1 + (int)(rnd()%N);
                long long de = delta(i);
                if(de<=0 || rndd() < exp(-(double)de/T)) apply(i,de);
            }
            T*=alpha;
        }
        /* steepest descent to local opt: random order best improvement */
        for(int pass=0;pass<200;pass++){
            int improved=0;
            for(int i=1;i<=N;i++){
                long long de=delta(i);
                if(de<0){ apply(i,de); improved=1; }
            }
            if(!improved) break;
        }
        if(Ecur<bestE){
            bestE=Ecur; for(int i=1;i<=N;i++) bestx[i]=x[i];
            writebest(out);
            fprintf(stderr,"restart %d E=%lld\n",restart,bestE);
        }
    }
    printf("BEST %lld\n",bestE);
    return 0;
}

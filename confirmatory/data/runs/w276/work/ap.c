#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650

static int *A;
static int Nd[N+1];

static inline int Aat(int i,int j){return A[i*N+j];}

void buildA(void){
    A = malloc(sizeof(int)*N*N);
    for(int d=1; d<=N; d++) Nd[d] = N/d;
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int gd=a;
        int s=0;
        for(int d=1; d<=gd; d++) if(gd%d==0){
            int mi=i/d, mj=j/d; int mx = mi>mj?mi:mj;
            s += Nd[d] - mx + 1;
        }
        A[(i-1)*N+(j-1)]=s;
    }
}

static int x[N+1];
static long long g[N+1];

long long energyOf(int *xx){
    for(int i=1;i<=N;i++){ long long s=0; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) s += (long long)row[j-1]*xx[j]; g[i]=s; }
    long long E=0; for(int i=1;i<=N;i++) E += (long long)xx[i]*g[i];
    return E;
}

long long energyDirect(int *xx){
    long long E=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xx[i]; E+=t*t; } }
    return E;
}

static unsigned long long rngs;
static inline unsigned long long rnd64(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }

int bestx[N+1]; long long bestE;

void saveBest(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
void saveCur(const char *fn){
    FILE *f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
void loadSeq(const char *fn){
    FILE *f=fopen(fn,"r"); if(!f) return;
    int c,k=1; while((c=fgetc(f))!=EOF && k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} }
    fclose(f);
}
void consider(long long E){
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
}

/* greedy descent: sweep until no improving flip; returns final E */
long long greedy(long long E){
    int improved=1;
    while(improved){
        improved=0;
        for(int i=1;i<=N;i++){
            long long delta = -4LL*x[i]*(g[i] - (long long)Aat(i-1,i-1)*x[i]);
            if(delta<0){
                E+=delta; long long c=-2LL*x[i]; int *row=&A[(i-1)*N];
                for(int j=1;j<=N;j++) g[j]+=c*row[j-1];
                x[i]=-x[i]; improved=1;
            }
        }
    }
    return E;
}

void anneal(int sweeps, double T0, double T1){
    for(int i=1;i<=N;i++) x[i]= (rnd64()&1)?1:-1;
    long long E=energyOf(x);
    consider(E);
    for(int s=0;s<sweeps;s++){
        double T = T0*pow(T1/T0, (double)s/(double)(sweeps>1?sweeps-1:1));
        long long Ti = (long long)T;
        for(int k=0;k<N;k++){
            int i = 1+rndint(N);
            long long delta = -4LL*x[i]*(g[i] - (long long)Aat(i-1,i-1)*x[i]);
            if(delta<=Ti){
                E += delta;
                long long c = -2LL*x[i];
                int *row=&A[(i-1)*N];
                for(int j=1;j<=N;j++) g[j] += c*row[j-1];
                x[i] = -x[i];
            }
        }
        if(E<bestE) consider(E);
    }
}

int main(int argc,char**argv){
    buildA();
    bestE = 1000000000000LL;
    rngs = 88172645463325252ULL;
    if(argc>1) rngs ^= (unsigned long long)atoll(argv[1])*2654435761ULL + 12345;
    for(int i=0;i<20;i++) rnd64();
    int sweeps = argc>2?atoi(argv[2]):2000;
    double T0 = argc>3?atof(argv[3]):1000.0;
    double T1 = argc>4?atof(argv[4]):0.5;
    int nrest = argc>5?atoi(argv[5]):5;
    const char *out = argc>6?argv[6]:"/work/best.txt";
    for(int r=0;r<nrest;r++){
        anneal(sweeps,T0,T1);
    }
    printf("bestE(anneal)=%lld\n",bestE);
    memcpy(x,bestx,sizeof(int)*(N+1)); long long E=energyOf(x); E=greedy(E);
    printf("after greedy=%lld  direct=%lld\n",E,energyDirect(x));
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
    saveBest(out);
    printf("bestE=%lld\n",bestE);
    return 0;
}

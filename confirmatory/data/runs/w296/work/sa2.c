#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int C[N][N];
static int x[N], h[N], bestx[N];
static long long E, best;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static int gcdi(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }

static void buildC(void){
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int g=gcdi(i,j), mx = i>j?i:j, c=0;
        for(int d=1;d<=g;d++) if(g%d==0) c += N/d - mx/d + 1;
        C[i-1][j-1]=c;
    }
}
static long long energy_direct(const int *xx){
    long long e=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=xx[i-1]; e += (long long)t*t; } }
    return e;
}
static long long energy_quad(void){
    long long e=0;
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s += (long long)C[i][j]*x[j]; e += s*x[i]; }
    return e;
}
static void recompute_h(void){
    for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) if(j!=i) s += (long long)C[i][j]*x[j]; h[i]=(int)s; }
}
static inline void flip(int k){
    int xk=x[k];
    E += -4LL*xk*h[k];
    for(int j=0;j<N;j++) if(j!=k) h[j] -= 2*C[j][k]*xk;
    x[k] = -xk;
}
static void save(const char *fn,const int *xx){
    FILE *f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(xx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static int load(const char *fn,int *xx){
    FILE *f=fopen(fn,"r"); if(!f) return 0;
    int c, i=0;
    while((c=fgetc(f))!=EOF){ if(c=='+'){ if(i<N) xx[i++]=1;} else if(c=='-'){ if(i<N) xx[i++]=-1;} }
    fclose(f); return i==N;
}
static double nowt(struct timespec t0){ struct timespec t1; clock_gettime(CLOCK_MONOTONIC,&t1); return (t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec); }

static void polish(void){
    for(;;){
        int bk=-1; int bd=0;
        for(int k=0;k<N;k++){ int dE=-4*x[k]*h[k]; if(dE<bd){bd=dE;bk=k;} }
        if(bk<0) break;
        flip(bk);
    }
}

int main(int argc,char**argv){
    double seconds = argc>1?atof(argv[1]):10.0;
    rs = argc>2?strtoull(argv[2],0,10):12345;
    int seedmode = argc>3?atoi(argv[3]):0;
    int L = argc>4?atoi(argv[4]):1000;
    const char *out = argc>5?argv[5]:"/work/best.txt";
    if(rs==0) rs=88172645463325252ULL;
    buildC();
    struct timespec t0; clock_gettime(CLOCK_MONOTONIC,&t0);
    if(seedmode==1){ if(!load(out,x)) seedmode=0; }
    if(seedmode==0) for(int i=0;i<N;i++) x[i] = (rnd()&1)?1:-1;
    if(seedmode==2){ if(!load(out,x)) seedmode=0; }
    E = energy_quad(); recompute_h();
    polish();
    best=E; memcpy(bestx,x,sizeof x);
    save(out,bestx);
    long long *hist = malloc(sizeof(long long)*(size_t)L);
    for(int i=0;i<L;i++) hist[i]=E;
    long long iter=0; long long v=0;
    double lastsavet=0;
    for(;;){
        if((iter & 255)==0){
            double t=nowt(t0);
            if(t>=seconds) break;
            if(t-lastsavet>1.0){ save(out,bestx); lastsavet=t; }
        }
        int k = (int)(rnd()%(unsigned)N);
        long long dE = -4LL*x[k]*h[k];
        long long nE = E+dE;
        if(dE<=0 || nE <= hist[v]){
            flip(k);
            if(E<best){ best=E; memcpy(bestx,x,sizeof x); }
        }
        if(E < hist[v]) hist[v]=E;
        if(++v==L) v=0;
        iter++;
    }
    polish();
    if(E<best){ best=E; memcpy(bestx,x,sizeof x); }
    save(out,bestx);
    printf("seed %llu L %d best %lld iters %lld direct %lld\n",rs,L,best,iter,energy_direct(bestx));
    return 0;
}

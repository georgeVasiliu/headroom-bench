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
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;}
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0);}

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

int main(int argc,char**argv){
    double seconds = argc>1?atof(argv[1]):10.0;
    rs = argc>2?strtoull(argv[2],0,10):12345;
    if(rs==0) rs=88172645463325252ULL;
    double T0 = argc>3?atof(argv[3]):200.0;
    double T1 = argc>4?atof(argv[4]):0.5;
    const char *out = argc>5?argv[5]:"/work/best.txt";
    int seedmode = argc>6?atoi(argv[6]):0; /* 0 random start, 1 load out */
    buildC();
    struct timespec t0; clock_gettime(CLOCK_MONOTONIC,&t0);
    if(seedmode==1){ if(!load(out,x)) seedmode=0; }
    if(seedmode==0) for(int i=0;i<N;i++) x[i] = (rnd()&1)?1:-1;
    E = energy_quad(); recompute_h();
    best=E; memcpy(bestx,x,sizeof x);
    save(out,bestx);
    double lastsavet=0;
    long long iter=0;
    double T=T0;
    for(;;){
        if((iter & 255)==0){
            double t=nowt(t0);
            if(t>=seconds) break;
            T = T0*pow(T1/T0,t/seconds);
            if(t-lastsavet>1.0){ save(out,bestx); lastsavet=t; }
        }
        int k = (int)(rnd()%(unsigned)N);
        int dE = -4*x[k]*h[k];
        if(dE<=0 || rnd01() < exp(-(double)dE/T)){
            flip(k);
            if(E<best){ best=E; memcpy(bestx,x,sizeof x); }
        }
        iter++;
    }
    memcpy(x,bestx,sizeof x); E=energy_quad(); recompute_h();
    for(;;){ int bk=-1,bd=0; for(int k=0;k<N;k++){ int dE=-4*x[k]*h[k]; if(dE<bd){bd=dE;bk=k;} } if(bk<0) break; flip(bk); }
    for(;;){ /* 2-opt */
        long long bd=0; int bi=-1,bj=-1;
        for(int i=0;i<N;i++){ int xi=x[i]; long long hi=h[i];
            for(int j=i+1;j<N;j++){ long long d = -4LL*(xi*hi + x[j]*h[j]) + 8LL*C[i][j]*xi*x[j];
                if(d<bd){bd=d;bi=i;bj=j;} } }
        if(bi<0) break;
        flip(bi); flip(bj);
        for(;;){ int bk=-1; int bdd=0; for(int k=0;k<N;k++){ int dE=-4*x[k]*h[k]; if(dE<bdd){bdd=dE;bk=k;} } if(bk<0) break; flip(bk); }
    }
    if(E<best){ best=E; memcpy(bestx,x,sizeof x); }
    save(out,bestx);
    printf("seed %llu best %lld iters %lld direct %lld\n",rs,best,iter,energy_direct(bestx));
    return 0;
}

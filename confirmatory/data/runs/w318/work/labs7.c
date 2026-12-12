#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 178
#define OFF 200
#define SZ 1024

static int a[N+2], A2[SZ], C[N+2];
static int dcm[N+2][N+2], dE[N+2];
static int E, gBest, bestA[N+2];
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (uint64_t)m); }

static void sync_A(void){ memset(A2,0,sizeof A2); for(int i=1;i<=N;i++) A2[OFF+i]=a[i]; }
static void initE(void){
    sync_A(); E=0;
    for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; E+=s*s; }
}
static void save(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    f=fopen("/work/solution.txt","w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"SAVED E=%d MF=%.3f\n",gBest,15842.0/gBest);
}
static int trueE(void){ int e=0; for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; e+=s*s; } return e; }
static inline void check_best(void){ if(E<gBest){ int t=trueE(); if(t<gBest){ gBest=t; memcpy(bestA,a,sizeof(int)*(N+2)); save(); } } }

/* fill dcm[i][*], dE[i] for all i */
static void compute_all(void){
    for(int i=1;i<=N;i++){
        int ai=a[i], de=0;
        const int *lo=A2+OFF-i, *hi=A2+OFF+i;
        for(int k=1;k<N;k++){
            int d=-2*ai*(lo[k]+hi[k]);
            dcm[i][k]=d;
            de+=(2*C[k]+d)*d;
        }
        dE[i]=de;
    }
}
static void apply_pair(int i,int j){
    int ai=a[i], aj=a[j];
    int kij = j-i; if(kij<0) kij=-kij;
    int corr = 4*ai*aj;
    int de=0;
    for(int k=1;k<N;k++){
        int d = dcm[i][k]+dcm[j][k] + (k==kij? corr : 0);
        de += (2*C[k]+d)*d;
        C[k] += d;
    }
    E += de;
    a[i]=-ai; a[j]=-aj;
    A2[OFF+i]=-ai; A2[OFF+j]=-aj;
}
static void apply_single(int i){
    int ai=a[i];
    for(int k=1;k<N;k++){ int d=dcm[i][k]; C[k]+=d; }
    /* E already updated via dE */
    E += dE[i];
    a[i]=-ai; A2[OFF+i]=-ai;
}

int main(int argc, char **argv){
    double secs = argc>1?atof(argv[1]):10.0;
    long seed = argc>2?atol(argv[2]):1;
    rs=(uint64_t)seed*2654435761ULL+88172645463325252ULL;
    for(int i=0;i<20;i++) rnd();
    FILE *f=fopen("/work/best.txt","r");
    int have=0;
    if(f){ char buf[4096];
        if(fgets(buf,sizeof buf,f)){ int n=0;
            for(char *p=buf;*p&&n<N;p++){ if(*p=='+')a[++n]=1; else if(*p=='-')a[++n]=-1; }
            if(n==N) have=1; }
        fclose(f); }
    if(!have) for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    initE(); gBest=E; memcpy(bestA,a,sizeof(int)*(N+2));
    fprintf(stderr,"start E=%d\n",E);
    clock_t t0=clock();
    long niter=0, npair=0, npert=0;
    for(;;){
        if(((++niter)&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC >= secs) break;
        /* 1-opt descent */
        for(;;){
            compute_all();
            int bj=-1,bd=0;
            for(int i=1;i<=N;i++) if(bj<0||dE[i]<bd){ bj=i; bd=dE[i]; }
            if(bd>=0) break;
            apply_single(bj);
            check_best();
        }
        /* best pair move */
        int bde=0, bi=-1, bj=-1;
        for(int i=1;i<=N;i++){
            for(int j=i+1;j<=N;j++){
                int dot=0;
                const int *di=dcm[i], *dj=dcm[j];
                for(int k=1;k<N;k++) dot += di[k]*dj[k];
                int kij=j-i, corr=4*a[i]*a[j];
                int de = dE[i]+dE[j]+2*dot;
                int dk = di[kij]+dj[kij];
                de += 2*C[kij]*corr + 2*dk*corr + corr*corr;
                if(de<bde){ bde=de; bi=i; bj=j; }
            }
        }
        if(bi>0){ apply_pair(bi,bj); npair++; check_best(); }
        else {
            /* 2-opt local optimum: perturb */
            int q=2+rndint(5);
            for(int t=0;t<q;t++){
                int i=1+rndint(N);
                /* single flip without dcm: recompute cheaply */
                int ai=a[i], de=0;
                for(int k=1;k<N;k++){
                    int s=0;
                    if(i-k>=1) s+=a[i-k];
                    if(i+k<=N) s+=a[i+k];
                    int d=-2*ai*s;
                    de+=(2*C[k]+d)*d; C[k]+=d;
                }
                E+=de; a[i]=-ai; A2[OFF+i]=-ai;
            }
            npert++;
        }
    }
    printf("bestE=%d MF=%.3f pairs=%ld perts=%ld\n",gBest,15842.0/gBest,npair,npert);
    return 0;
}

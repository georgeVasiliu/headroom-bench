#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 32
static int n;
static signed char A[MAXN][MAXN];
static long double B[MAXN][MAXN]; // inverse
static long double curdet; // |det|
static signed char bestA[MAXN][MAXN];
static long double bestdet;
static unsigned long long rngstate;
static inline unsigned long long rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double rnd01(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

// exact-ish det via long double LU
static long double det_from_A(void){
    long double M[MAXN][MAXN];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)M[i][j]=(long double)A[i][j];
    long double d=1.0L;
    for(int k=0;k<n;k++){
        int piv=-1; long double bv=0;
        for(int i=k;i<n;i++){ long double v=fabsl(M[i][k]); if(v>bv){bv=v;piv=i;} }
        if(piv<0||bv==0.0L) return 0.0L;
        if(piv!=k){ for(int j=0;j<n;j++){ long double t=M[k][j];M[k][j]=M[piv][j];M[piv][j]=t;} d=-d; }
        d*=M[k][k];
        long double inv=1.0L/M[k][k];
        for(int i=k+1;i<n;i++){
            long double f=M[i][k]*inv;
            if(f!=0.0L) for(int j=k+1;j<n;j++) M[i][j]-=f*M[k][j];
        }
    }
    return d;
}

// compute inverse B and det from A
static long double invert_A(void){
    static long double M[MAXN][2*MAXN];
    for(int i=0;i<n;i++){
        for(int j=0;j<n;j++){ M[i][j]=(long double)A[i][j]; M[i][n+j]=(i==j)?1.0L:0.0L; }
    }
    long double d=1.0L;
    for(int k=0;k<n;k++){
        int piv=-1; long double bv=0;
        for(int i=k;i<n;i++){ long double v=fabsl(M[i][k]); if(v>bv){bv=v;piv=i;} }
        if(piv<0||bv==0.0L) return 0.0L;
        if(piv!=k){ for(int j=0;j<2*n;j++){ long double t=M[k][j];M[k][j]=M[piv][j];M[piv][j]=t;} d=-d; }
        d*=M[k][k];
        long double inv=1.0L/M[k][k];
        for(int j=0;j<2*n;j++) M[k][j]*=inv;
        for(int i=0;i<n;i++){
            if(i==k) continue;
            long double f=M[i][k];
            if(f!=0.0L) for(int j=0;j<2*n;j++) M[i][j]-=f*M[k][j];
        }
    }
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) B[i][j]=M[i][n+j];
    return fabsl(d);
}

static void save_best(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) fprintf(f,"%d ",(int)bestA[i][j]); fprintf(f,"\n"); }
    fclose(f);
}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    rngstate=(unsigned long long)strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
    if(!rngstate) rngstate=88172645463325252ULL;
    long long iters=atoll(argv[3]);
    double Thi=atof(argv[4]), Tlo=atof(argv[5]);
    const char*outpath=argv[6];
    int restarts=atoi(argv[7]);
    bestdet=-1;

    for(int r=0;r<restarts;r++){
        // random start: first row/col = +1
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++) A[i][j]=0;
        }
        for(int i=0;i<n;i++)for(int j=0;j<n;j++) if(i!=j){
            if(i==0||j==0) A[i][j]=1;
            else A[i][j]=(rnd()&1)?1:-1;
        }
        curdet=invert_A();
        if(curdet<=0) { continue; }
        for(long long it=0; it<iters; it++){
            double T=Thi*pow(Tlo/Thi,(double)it/(double)iters);
            int i=1+(int)(rnd()%(unsigned long long)(n-1));
            int j=1+(int)(rnd()%(unsigned long long)(n-1));
            if(i==j) continue;
            long double delta=-2.0L*(long double)A[i][j];
            long double fac=1.0L+delta*B[j][i];
            if(fabsl(fac)<1e-6L) continue;
            long double nd=curdet*fabsl(fac);
            long double dlog=logl(fabsl(fac));
            int accept=0;
            if(dlog>0) accept=1;
            else if(rnd01()<exp((double)(dlog/T))) accept=1;
            if(accept){
                // update B and A
                long double coef=delta/fac;
                static long double ci[MAXN], rj[MAXN];
                for(int k=0;k<n;k++) ci[k]=B[k][i];
                for(int k=0;k<n;k++) rj[k]=B[j][k];
                for(int k=0;k<n;k++)for(int l=0;l<n;l++) B[k][l]-=coef*ci[k]*rj[l];
                A[i][j]=(signed char)(-A[i][j]);
                curdet=nd;
                if(curdet>bestdet){
                    bestdet=curdet; memcpy(bestA,A,sizeof(A));
                    if(outpath && outpath[0]) save_best(outpath);
                }
            }
            if((it&65535)==0){
                // refresh numerically
                long double d2=invert_A();
                if(d2>0) curdet=d2;
            }
        }
    }
    printf("BEST %.0Lf\n",bestdet);
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) printf("%d ",(int)bestA[i][j]); printf("\n"); }
    return 0;
}

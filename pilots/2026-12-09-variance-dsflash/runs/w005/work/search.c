#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 23
static int S[N][N];
static double inv[N][N];
static double detv;
static int bestS[N][N];
static double bestAbs = -1.0;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

/* Gauss-Jordan inverse + det */
static double invert(double M[N][N], double out[N][N]){
    static double a[N][2*N];
    int i,j,k;
    for(i=0;i<N;i++){ for(j=0;j<N;j++){a[i][j]=M[i][j]; a[i][N+j]=(i==j)?1.0:0.0;} }
    double det=1.0;
    for(k=0;k<N;k++){
        int p=k; double mx=fabs(a[k][k]);
        for(i=k+1;i<N;i++){ double v=fabs(a[i][k]); if(v>mx){mx=v;p=i;} }
        if(mx<1e-290){ return 0.0; }
        if(p!=k){ for(j=0;j<2*N;j++){double t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;} det=-det; }
        double pv=a[k][k]; det*=pv; double ip=1.0/pv;
        for(j=0;j<2*N;j++) a[k][j]*=ip;
        for(i=0;i<N;i++){ if(i!=k){ double f=a[i][k]; if(f!=0.0){ double*ai=a[i]; const double*ak=a[k]; for(j=0;j<2*N;j++) ai[j]-=f*ak[j]; } } }
    }
    for(i=0;i<N;i++) for(j=0;j<N;j++) out[i][j]=a[i][N+j];
    return det;
}

static void sync(void){
    static double M[N][N];
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) M[i][j]=(double)S[i][j];
    detv = invert(M, inv);
}

/* flip entry (i,j), update inv by Sherman-Morrison */
static void applyflip(int i,int j){
    double sold = (double)S[i][j];
    double rowj[N];
    for(int c=0;c<N;c++) rowj[c]=inv[j][c];
    double s = 1.0 + (-2.0*sold)*inv[j][i];
    double sc = 1.0/s;
    for(int r=0;r<N;r++){
        double f = -2.0*sold*inv[r][i]*sc;
        double*ir=inv[r];
        for(int c=0;c<N;c++) ir[c]-=f*rowj[c];
    }
    detv *= s;
    S[i][j] = -S[i][j];
}

static double absdet(void){ return fabs(detv); }

static int nflips=0;
static void maybe_sync(void){ if(++nflips>150){ nflips=0; sync(); } }

static double single_ascent(void){
    for(;;){
        double bestf=1.0+1e-11; int bi=-1,bj=-1;
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){
            double f = 1.0 - 2.0*(double)S[i][j]*inv[j][i];
            double af = fabs(f);
            if(af>bestf){bestf=af;bi=i;bj=j;}
        }
        if(bi<0) break;
        applyflip(bi,bj); maybe_sync();
    }
    return absdet();
}

static double pair_ascent(void){
    for(;;){
        double bestf=1.0+1e-11; int bi=-1,bj=-1,bk=-1,bl=-1;
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){
            double s1=(double)S[i][j];
            double a11 = -2.0*s1*inv[j][i];
            for(int k=i;k<N;k++) for(int l=0;l<N;l++){
                if(k==l) continue;
                if(k==i && l<=j) continue;
                double s2=(double)S[k][l];
                double a12 = -2.0*s2*inv[j][k];
                double a21 = -2.0*s1*inv[l][i];
                double a22 = -2.0*s2*inv[l][k];
                double f = (1.0+a11)*(1.0+a22) - a12*a21;
                double af=fabs(f);
                if(af>bestf){bestf=af;bi=i;bj=j;bk=k;bl=l;}
            }
        }
        if(bi<0) break;
        applyflip(bi,bj); maybe_sync();
        applyflip(bk,bl); maybe_sync();
    }
    return absdet();
}

static void randomize(void){
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) S[i][j]= (i==j)?0:((xr()&1)?1:-1);
    nflips=0; sync();
}

static void perturb(int k){
    for(int t=0;t<k;t++){ int i=xr()%N,j=xr()%N; if(i==j) continue; S[i][j]=-S[i][j]; }
    nflips=0; sync();
}

static void savebest(double v){
    if(v>bestAbs){ bestAbs=v; memcpy(bestS,S,sizeof(S)); }
}

static void writefile(const char*path,int M[N][N]){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ fprintf(f,"%s%d",j?" ":"",M[i][j]); } fprintf(f,"\n"); }
    fclose(f);
}

int main(int argc,char**argv){
    double tlim = argc>1? atof(argv[1]) : 10.0;
    clock_t t0=clock();
    long iter=0;
    randomize();
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        iter++;
        if(iter%50==1) randomize(); else perturb(1+xr()%40);
        single_ascent(); maybe_sync();
        pair_ascent(); maybe_sync();
        single_ascent(); maybe_sync();
        double v=absdet();
        savebest(v);
        if(v>=bestAbs){ /* current best */ }
    }
    printf("iters=%ld bestAbs=%.6e  (%.4f s)\n",iter,bestAbs,(double)(clock()-t0)/CLOCKS_PER_SEC);
    writefile("/work/best.txt",bestS);
    return 0;
}

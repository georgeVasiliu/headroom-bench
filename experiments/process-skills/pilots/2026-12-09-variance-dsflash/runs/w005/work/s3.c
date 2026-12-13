#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 23
static int S[N][N]; static double inv[N][N]; static double detv;
static int bestS[N][N]; static double bestAbs=-1.0;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double invert(double M[N][N],double out[N][N]){
    static double a[N][2*N]; int i,j,k;
    for(i=0;i<N;i++){for(j=0;j<N;j++){a[i][j]=M[i][j];a[i][N+j]=(i==j)?1.0:0.0;}}
    double det=1.0;
    for(k=0;k<N;k++){ int p=k; double mx=fabs(a[k][k]);
        for(i=k+1;i<N;i++){double v=fabs(a[i][k]); if(v>mx){mx=v;p=i;}}
        if(mx<1e-290) return 0.0;
        if(p!=k){for(j=0;j<2*N;j++){double t=a[k][j];a[k][j]=a[p][j];a[p][j]=t;} det=-det;}
        double pv=a[k][k]; det*=pv; double ip=1.0/pv;
        for(j=0;j<2*N;j++) a[k][j]*=ip;
        for(i=0;i<N;i++){ if(i!=k){ double f=a[i][k]; if(f!=0.0){double*ai=a[i];const double*ak=a[k]; for(j=0;j<2*N;j++) ai[j]-=f*ak[j];}}}
    }
    for(i=0;i<N;i++) for(j=0;j<N;j++) out[i][j]=a[i][N+j];
    return det;
}
static void sync(void){ static double M[N][N];
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) M[i][j]=(double)S[i][j]; detv=invert(M,inv); }
static void applyflip(int i,int j){
    double sold=(double)S[i][j], rowj[N];
    for(int c=0;c<N;c++) rowj[c]=inv[j][c];
    double s=1.0+(-2.0*sold)*inv[j][i], sc=1.0/s;
    for(int r=0;r<N;r++){ double f=-2.0*sold*inv[r][i]*sc; double*ir=inv[r];
        for(int c=0;c<N;c++) ir[c]-=f*rowj[c]; }
    detv*=s; S[i][j]=-S[i][j];
}
static void single_ascent(void){
    for(;;){ double bf=1.0+1e-11; int bi=-1,bj=-1;
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){
            double af=fabs(1.0-2.0*(double)S[i][j]*inv[j][i]); if(af>bf){bf=af;bi=i;bj=j;} }
        if(bi<0) break; applyflip(bi,bj); }
}
static void pair_ascent(void){
    for(;;){ double bf=1.0+1e-11; int bi=-1,bj=-1,bk=-1,bl=-1;
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){
            double s1=(double)S[i][j], a11=-2.0*s1*inv[j][i];
            for(int k=i;k<N;k++) for(int l=0;l<N;l++){ if(k==l) continue; if(k==i&&l<=j) continue;
                double s2=(double)S[k][l];
                double af=fabs((1.0+a11)*(1.0-2.0*s2*inv[l][k])-(-2.0*s2*inv[j][k])*(-2.0*s1*inv[l][i]));
                if(af>bf){bf=af;bi=i;bj=j;bk=k;bl=l;} } }
        if(bi<0) break; applyflip(bi,bj); applyflip(bk,bl); }
}
static void descend(void){ sync(); single_ascent(); sync(); pair_ascent(); sync(); single_ascent(); sync(); }
static void randomize(void){ for(int i=0;i<N;i++) for(int j=0;j<N;j++) S[i][j]=(i==j)?0:((xr()&1)?1:-1); sync(); }
static void writefile(const char*p,int M[N][N]){ FILE*f=fopen(p,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++) fprintf(f,"%s%d",j?" ":"",M[i][j]); fprintf(f,"\n");} fclose(f); }
static void consider(void){ double v=fabs(detv); if(v>bestAbs){ bestAbs=v; memcpy(bestS,S,sizeof(S)); writefile("/work/best3.txt",bestS);
        printf("  new best %.6e\n",v); fflush(stdout);} }
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    rs=argc>2?strtoull(argv[2],0,10):1234567ULL;
    int mode=argc>3?atoi(argv[3]):0;
    clock_t t0=clock(); long acc=0,mov=0;
    FILE*f=fopen("/work/best3.txt","r");
    if(f){int ok=1; for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&S[i][j])!=1) ok=0; fclose(f);
        if(ok){sync(); bestAbs=fabs(detv); memcpy(bestS,S,sizeof(S));} else randomize(); }
    else randomize();
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        int K = 300000; double T=0.04, dec=pow(0.002/0.04, 1.0/K);
        for(int s=0;s<K;s++){
            int i=xr()%N, j=xr()%N; if(i==j) continue; mov++;
            double f=1.0-2.0*(double)S[i][j]*inv[j][i];
            double lf=log(fabs(f));
            int take = (lf>0.0) || (urand()<exp(lf/T));
            if(take){ applyflip(i,j); acc++; if((acc&255)==0) sync(); }
            T*=dec;
            if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        }
        descend(); consider();
        if(mode==0 && urand()<0.3) randomize();
        else { memcpy(S,bestS,sizeof(S)); sync();
               int k=1+(int)(urand()*6); for(int t=0;t<k;t++){int a=xr()%N,b=xr()%N; if(a!=b) S[a][b]=-S[a][b];} sync(); }
    }
    printf("mode=%d mov=%ld acc=%ld best=%.6e (%.2fs)\n",mode,mov,acc,bestAbs,(double)(clock()-t0)/CLOCKS_PER_SEC);
    return 0;
}

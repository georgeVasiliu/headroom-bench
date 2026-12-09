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
static void writefile(const char*p,int M[N][N]){ FILE*f=fopen(p,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++) fprintf(f,"%s%d",j?" ":"",M[i][j]); fprintf(f,"\n");} fclose(f); }
static void consider(void){ double v=fabs(detv);
    if(v>bestAbs*(1.0+1e-12)){ bestAbs=v; memcpy(bestS,S,sizeof(S)); writefile("/work/solution.txt",bestS);
        printf("  best %.10e  (%.1fs)\n",v,(double)clock()/CLOCKS_PER_SEC); fflush(stdout);} }

/* --- rich descent --- */
static int bestmoves[4][2]; static int nmv;
static double evalk(int k,int mi[][2],int mj[][2]){
    /* M[a][b] = -2*S[i_b][j_b]*inv[j_a][i_b] */
    double M[4][4];
    for(int a=0;a<k;a++) for(int b=0;b<k;b++)
        M[a][b] = -2.0*(double)S[mi[b][0]][mj[b][0]]*inv[mj[a][0]][mi[b][0]];
    if(k==1) return 1.0+M[0][0];
    if(k==2) return (1.0+M[0][0])*(1.0+M[1][1])-M[0][1]*M[1][0];
    if(k==3) return (1.0+M[0][0])*((1.0+M[1][1])*(1.0+M[2][2])-M[1][2]*M[2][1])
        - M[0][1]*(M[1][0]*(1.0+M[2][2])-M[1][2]*M[2][0])
        + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);
    /* k==4 : expansion along first row */
    double det=0.0;
    for(int c=0;c<4;c++){
        double sub[3][3]; int r=0;
        for(int a=1;a<4;a++){ int cc=0; for(int b=0;b<4;b++){ if(b==c) continue; sub[r][cc++]=M[a][b]; } r++; }
        double d3 = sub[0][0]*(sub[1][1]*sub[2][2]-sub[1][2]*sub[2][1])
                  - sub[0][1]*(sub[1][0]*sub[2][2]-sub[1][2]*sub[2][0])
                  + sub[0][2]*(sub[1][0]*sub[2][1]-sub[1][1]*sub[2][0]);
        double sgn = (c%2)? -1.0 : 1.0;
        det += sgn*M[0][c]*d3;
    }
    return det;
}
static void rich_descent(void){
    for(;;){
        double bf=1.0+1e-11; int bi[4][2]; int bk=0;
        int mi[4][2], mj[4][2];
        /* singles */
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){
            mi[0][0]=i;mj[0][0]=j;
            double af=fabs(evalk(1,mi,mj)); if(af>bf){bf=af;bi[0][0]=i;bi[0][1]=j;bk=1;} }
        /* pairs */
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(i!=j){ mi[0][0]=i;mj[0][0]=j;
            for(int k=i;k<N;k++) for(int l=0;l<N;l++){ if(k==l) continue; if(k==i&&l<=j) continue;
                mi[1][0]=k;mj[1][0]=l;
                double af=fabs(evalk(2,mi,mj));
                if(af>bf){bf=af;bi[0][0]=i;bi[0][1]=j;bi[1][0]=k;bi[1][1]=l;bk=2;} } }
        /* triples within a row */
        for(int i=0;i<N;i++){ int cols[22],nc=0; for(int j=0;j<N;j++) if(j!=i) cols[nc++]=j;
            for(int a=0;a<nc;a++) for(int b=a+1;b<nc;b++) for(int c=b+1;c<nc;c++){
                mi[0][0]=i;mj[0][0]=cols[a]; mi[1][0]=i;mj[1][0]=cols[b]; mi[2][0]=i;mj[2][0]=cols[c];
                double af=fabs(evalk(3,mi,mj));
                if(af>bf){bf=af;bi[0][0]=i;bi[0][1]=cols[a];bi[1][0]=i;bi[1][1]=cols[b];bi[2][0]=i;bi[2][1]=cols[c];bk=3;} } }
        /* rectangles */
        for(int i=0;i<N;i++) for(int k=i+1;k<N;k++)
            for(int j=0;j<N;j++) for(int l=j+1;l<N;l++){
                mi[0][0]=i;mj[0][0]=j; mi[1][0]=i;mj[1][0]=l; mi[2][0]=k;mj[2][0]=j; mi[3][0]=k;mj[3][0]=l;
                double af=fabs(evalk(4,mi,mj));
                if(af>bf){bf=af;for(int t=0;t<4;t++){bi[t][0]=mi[t][0];bi[t][1]=mj[t][0];}bk=4;} }
        if(bk==0) break;
        for(int t=0;t<bk;t++) applyflip(bi[t][0],bi[t][1]);
        sync();
    }
}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0;
    rs=argc>2?strtoull(argv[2],0,10):1234567ULL;
    int mode=argc>3?atoi(argv[3]):0;
    clock_t t0=clock();
    FILE*f=fopen("/work/solution.txt","r");
    if(f){int ok=1; for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&S[i][j])!=1) ok=0; fclose(f);
        if(ok){sync(); bestAbs=fabs(detv); memcpy(bestS,S,sizeof(S));} else { for(int i=0;i<N;i++) for(int j=0;j<N;j++) S[i][j]=(i==j)?0:((xr()&1)?1:-1); sync();} }
    else { for(int i=0;i<N;i++) for(int j=0;j<N;j++) S[i][j]=(i==j)?0:((xr()&1)?1:-1); sync(); }
    if(mode==2){ rich_descent(); consider(); printf("rich done best=%.10e\n",bestAbs); return 0; }
    long acc=0,mov=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
        int K=getenv("K")?atoi(getenv("K")):400000; double T0=getenv("T0")?atof(getenv("T0")):0.05; double T1=getenv("T1")?atof(getenv("T1")):0.0015; double T=T0, dec=pow(T1/T0,1.0/K);
        for(int s=0;s<K;s++){
            mov++;
            int i=xr()%N, j=xr()%N; if(i==j) continue;
            if(xr()&1){ /* single */
                double f=1.0-2.0*(double)S[i][j]*inv[j][i];
                double lf=log(fabs(f));
                if(lf>0.0||urand()<exp(lf/T)){ applyflip(i,j); acc++; if((acc&511)==0) sync(); }
            } else { /* random pair: same row or same column */
                int i2,j2;
                if(xr()&1){ i2=i; do{ j2=xr()%N; }while(j2==i||j2==j); }
                else { j2=j; do{ i2=xr()%N; }while(i2==i||i2==j); }
                int mi[4][2],mj[4][2];
                mi[0][0]=i; mj[0][0]=j; mi[1][0]=i2; mj[1][0]=j2;
                double f=evalk(2,mi,mj);
                double lf=log(fabs(f));
                if(lf>0.0||urand()<exp(lf/T)){ applyflip(i,j); applyflip(i2,j2); acc+=2; if((acc&511)==0) sync(); }
            }
            T*=dec;
            if((mov&1023)==0){ consider(); if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
        }
        sync(); consider();
        /* restart from best with kick */
        memcpy(S,bestS,sizeof(S)); sync();
        int k=1+(int)(urand()*(getenv("KS")?atoi(getenv("KS")):4)); for(int t=0;t<k;t++){int a=xr()%N,b=xr()%N; if(a!=b) S[a][b]=-S[a][b];} sync();
    }
    printf("mode=%d mov=%ld best=%.10e\n",mode,mov,bestAbs);
    return 0;
}

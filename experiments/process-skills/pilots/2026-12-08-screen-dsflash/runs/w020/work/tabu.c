#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 23
typedef long long ll;
static int M[N][N];
static double Iv[N][N];
static double logdet;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double inv_compute(int A0[N][N], double inv[N][N]){
    double A[N][N], B[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++){A[i][j]=(double)A0[i][j];B[i][j]=(i==j);}
    double det=1.0;
    for(int k=0;k<N;k++){
        int p=k; double best=fabs(A[k][k]);
        for(int i=k+1;i<N;i++){ double v=fabs(A[i][k]); if(v>best){best=v;p=i;} }
        if(best<1e-12) return 0.0;
        if(p!=k){ for(int j=0;j<N;j++){double t=A[k][j];A[k][j]=A[p][j];A[p][j]=t;t=B[k][j];B[k][j]=B[p][j];B[p][j]=t;} det=-det; }
        double piv=A[k][k]; det*=piv; double rp=1.0/piv;
        for(int j=0;j<N;j++){ A[k][j]*=rp; B[k][j]*=rp; }
        for(int i=0;i<N;i++) if(i!=k){ double f=A[i][k]; if(f!=0.0){ for(int j=0;j<N;j++){A[i][j]-=f*A[k][j];B[i][j]-=f*B[k][j];} } }
    }
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) inv[i][j]=B[i][j];
    return det;
}
static ll bareiss(int A0[N][N]){
    ll A[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)A[i][j]=A0[i][j];
    ll prev=1, sg=1;
    for(int k=0;k<N-1;k++){
        if(A[k][k]==0){ int p=-1; for(int i=k+1;i<N;i++) if(A[i][k]!=0){p=i;break;} if(p<0) return 0;
            for(int j=0;j<N;j++){ll t=A[k][j];A[k][j]=A[p][j];A[p][j]=t;} sg=-sg; }
        for(int i=k+1;i<N;i++) for(int j=k+1;j<N;j++) A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/prev;
        prev=A[k][k];
    }
    return sg*A[N-1][N-1];
}
static ll bestdet=0; static int BM[N][N];
static double t0;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void savebest(void){
    FILE*f=fopen("best_tabu.txt","w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",M[i][j]);fprintf(f,"\n");}
    fclose(f);
}
static int tabu_i[N][N]; // iteration until which flip is forbidden
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):60.0;
    rs = argc>2?strtoull(argv[2],0,10):13579ULL;
    int ten = argc>3?(int)atoi(argv[3]):8;
    for(int i=0;i<50;i++) xr();
    t0=now();
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=(i==j)?0:(xr()&1?1:-1);
    memset(tabu_i,0,sizeof tabu_i);
    double det=inv_compute(M,Iv);
    if(det==0.0){ return 0; }
    logdet=log(fabs(det));
    long iter=0; long stag=0;
    while(now()-t0<tlim){
        iter++;
        double bestscore=-1e300; int bi=-1,bj=-1; double bestr=0;
        for(int i=0;i<N;i++){
            double colx[N]; /* not needed yet */
            for(int j=0;j<N;j++){
                if(i==j) continue;
                double delta=-2.0*M[i][j];
                double r=1.0+delta*Iv[j][i];
                double ar=fabs(r);
                if(ar<1e-8) continue;
                double sc=logdet+log(ar);
                int isTabu = tabu_i[i][j]>iter;
                if(isTabu && sc <= log(bestdet)+1e-12) continue;
                if(sc>bestscore+1e-15 || (sc>bestscore-1e-15 && (xr()&1))){ bestscore=sc;bi=i;bj=j;bestr=r; }
            }
        }
        if(bi<0){
            /* all tabu: clear */
            memset(tabu_i,0,sizeof tabu_i); continue;
        }
        double delta=-2.0*M[bi][bj];
        double rowj[N],colx[N];
        for(int b=0;b<N;b++) rowj[b]=Iv[bj][b];
        for(int a=0;a<N;a++) colx[a]=Iv[a][bi];
        M[bi][bj]+=(int)delta;
        double f=delta/bestr;
        for(int a=0;a<N;a++){ double c=f*colx[a]; if(c!=0.0) for(int b=0;b<N;b++) Iv[a][b]-=c*rowj[b]; }
        logdet+=log(fabs(bestr));
        tabu_i[bi][bj]=iter+ten+(int)(xr()%5);
        tabu_i[bj][bi]=iter+ten+(int)(xr()%5);
        if(logdet>log(bestdet)+1e-9){
            ll d=bareiss(M); if(d<0)d=-d;
            if(d>bestdet){ bestdet=d; memcpy(BM,M,sizeof M); savebest();
                printf("best %lld %.4f e15 it=%ld t=%.1f\n",(long long)d,(double)d/1e15,iter,now()-t0); fflush(stdout); stag=0;}
        } else stag++;
        /* periodic refresh of inverse */
        if((iter&4095)==0){ double d2=inv_compute(M,Iv); if(d2==0.0){ break; } logdet=log(fabs(d2)); }
        if(stag>400000){ /* restart */ 
            memcpy(M,BM,sizeof M);
            int kk=1+(int)(xr()%3);
            for(int q=0;q<kk;q++){int i=(int)(xr()%N),j=(int)(xr()%N); if(i!=j)M[i][j]=-M[i][j];}
            double d2=inv_compute(M,Iv);
            if(d2==0.0){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=(i==j)?0:(xr()&1?1:-1); d2=inv_compute(M,Iv); if(d2==0) continue; }
            logdet=log(fabs(d2)); memset(tabu_i,0,sizeof tabu_i); stag=0;
        }
    }
    printf("FINAL %lld\n",bestdet);
    return 0;
}

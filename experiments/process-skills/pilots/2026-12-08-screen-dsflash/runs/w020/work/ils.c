#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 23
typedef long long ll;
static int M[N][N];
static double Iv[N][N], detval;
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
    FILE*f=fopen("best_ils.txt","w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",M[i][j]);fprintf(f,"\n");}
    fclose(f);
}
/* rank-1 update: M += u v^T where change known. Provide via w vectors */
static int rowfix(int i){
    /* set row i to sign of cofactors */
    double colx[N];
    for(int a=0;a<N;a++) colx[a]=Iv[a][i];
    double w[N]; int any=0;
    for(int j=0;j<N;j++){
        w[j]=0.0;
        if(j==i) continue;
        int nv = (colx[j]>=0.0)?1:-1;
        w[j]=(double)(nv-M[i][j]);
        if(w[j]!=0.0) any=1;
    }
    if(!any) return 0;
    double d=1.0;
    for(int j=0;j<N;j++) d += w[j]*colx[j];
    if(fabs(d)<1e-12) return -1;
    for(int j=0;j<N;j++) if(w[j]!=0.0) M[i][j]+= (int)w[j];
    double t[N];
    for(int b=0;b<N;b++){ double s=0; for(int j=0;j<N;j++) s+=w[j]*Iv[j][b]; t[b]=s; }
    double id=1.0/d;
    for(int a=0;a<N;a++){ double c=colx[a]*id; if(c!=0.0) for(int b=0;b<N;b++) Iv[a][b]-=c*t[b]; }
    detval*=d;
    return 1;
}
static int colfix(int j){
    double rowx[N];
    for(int b=0;b<N;b++) rowx[b]=Iv[j][b];
    double w[N]; int any=0;
    for(int i=0;i<N;i++){
        w[i]=0.0;
        if(i==j) continue;
        int nv=(rowx[i]>=0.0)?1:-1;
        w[i]=(double)(nv-M[i][j]);
        if(w[i]!=0.0) any=1;
    }
    if(!any) return 0;
    double d=1.0;
    for(int i=0;i<N;i++) d += w[i]*rowx[i];
    if(fabs(d)<1e-12) return -1;
    for(int i=0;i<N;i++) if(w[i]!=0.0) M[i][j]+=(int)w[i];
    double t[N];
    for(int a=0;a<N;a++){ double s=0; for(int b=0;b<N;b++) s+=rowx[b]*Iv[a][b]; t[a]=s; }
    /* M' = M + w e_j^T ; Iv' = Iv - Iv w e_j^T Iv / d ; (Iv w)_a = sum_b Iv[a][b] w[b] */
    double u[N];
    for(int a=0;a<N;a++){ double s=0; for(int b=0;b<N;b++) s+=Iv[a][b]*w[b]; u[a]=s; }
    double id=1.0/d;
    for(int a=0;a<N;a++){ double c=u[a]*id; if(c!=0.0) for(int b=0;b<N;b++) Iv[a][b]-=c*rowx[b]; }
    detval*=d;
    return 1;
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):60.0;
    rs = argc>2?strtoull(argv[2],0,10):987654321ULL;
    for(int i=0;i<50;i++) xr();
    t0=now();
    int kickstrength = argc>3?(int)atoi(argv[3]):2;
    // initial random
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=(i==j)?0:(xr()&1?1:-1);
    while(1){
        detval=inv_compute(M,Iv);
        if(detval==0.0){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=(i==j)?0:(xr()&1?1:-1); detval=inv_compute(M,Iv); if(detval==0) continue; }
        if(detval<0){ detval=-detval; for(int j=0;j<N;j++) if(j!=0) M[0][j]=-M[0][j]; detval=inv_compute(M,Iv); if(detval<0) detval=-detval; }
        // ascend
        for(int round=0;round<40;round++){
            int ch=0;
            for(int k=0;k<N;k++){ int i=(int)(xr()%N); int r=rowfix(i); if(r==-1){detval=inv_compute(M,Iv); if(detval<=0) break;} if(r==1) ch+=r; }
            for(int k=0;k<N;k++){ int j=(int)(xr()%N); int r=colfix(j); if(r==-1){detval=inv_compute(M,Iv); if(detval<=0) break;} if(r==1) ch+=r; }
            if(ch==0) break;
            if(now()-t0>tlim) break;
        }
        ll d=bareiss(M); if(d<0)d=-d;
        if((double)d > 0.999*detval || 1) { /* numeric check */ }
        if(d>bestdet){ bestdet=d; memcpy(BM,M,sizeof M); savebest(); printf("best %lld  %.4f e15 t=%.1f\n",(long long)d,(double)d/1e15,now()-t0); fflush(stdout);}
        if(now()-t0>tlim) break;
        // restart: from best with kicks, or fresh random sometimes
        if((xr()%100)<85){ memcpy(M,BM,sizeof M);
            int kk = 1+(int)(xr()%kickstrength);
            for(int q=0;q<kk;q++){ int i=(int)(xr()%N), j=(int)(xr()%N); if(i!=j) M[i][j]=-M[i][j]; }
        } else { for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=(i==j)?0:(xr()&1?1:-1); }
    }
    printf("FINAL %lld\n",bestdet);
    return 0;
}

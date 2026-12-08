#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 23
typedef __int128 i128;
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
static i128 bareiss(int A0[N][N]){
    i128 A[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)A[i][j]=A0[i][j];
    i128 prev=1, sg=1;
    for(int k=0;k<N-1;k++){
        if(A[k][k]==0){ int p=-1; for(int i=k+1;i<N;i++) if(A[i][k]!=0){p=i;break;} if(p<0) return 0;
            for(int j=0;j<N;j++){i128 t=A[k][j];A[k][j]=A[p][j];A[p][j]=t;} sg=-sg; }
        for(int i=k+1;i<N;i++) for(int j=k+1;j<N;j++) A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])/prev;
        prev=A[k][k];
    }
    return sg*A[N-1][N-1];
}
static char* detstr(i128 v,char*buf){ if(v<0)v=-v; char tmp[64]; int t=0; if(v==0)tmp[t++]='0';
    while(v>0){ tmp[t++]='0'+(int)(v%10); v/=10;} for(int i=0;i<t;i++) buf[i]=tmp[t-1-i]; buf[t]=0; return buf; }
static double t0;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static char beststr[64]="0";
static void savebest(void){
    FILE*f=fopen("best2.txt","w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,"%s%d",j?" ":"",M[i][j]);fprintf(f,"\n");}
    fclose(f);
}
static void mkrand(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[i][j]=(i==j)?0:(xr()&1?1:-1); }
static int rowfix(int i){
    double colx[N];
    for(int a=0;a<N;a++) colx[a]=Iv[a][i];
    double w[N]; int any=0;
    for(int j=0;j<N;j++){
        w[j]=0.0; if(j==i) continue;
        int nv=(colx[j]>=0.0)?1:-1;
        w[j]=(double)(nv-M[i][j]);
        if(w[j]!=0.0) any=1;
    }
    if(!any) return 0;
    double d=1.0;
    for(int j=0;j<N;j++) d += w[j]*colx[j];
    if(fabs(d)<1e-10) return -1;
    for(int j=0;j<N;j++) if(w[j]!=0.0) M[i][j]+=(int)w[j];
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
        w[i]=0.0; if(i==j) continue;
        int nv=(rowx[i]>=0.0)?1:-1;
        w[i]=(double)(nv-M[i][j]);
        if(w[i]!=0.0) any=1;
    }
    if(!any) return 0;
    double d=1.0;
    for(int i=0;i<N;i++) d += w[i]*rowx[i];
    if(fabs(d)<1e-10) return -1;
    for(int i=0;i<N;i++) if(w[i]!=0.0) M[i][j]+=(int)w[i];
    double u[N];
    for(int a=0;a<N;a++){ double s=0; for(int b=0;b<N;b++) s+=Iv[a][b]*w[b]; u[a]=s; }
    double id=1.0/d;
    for(int a=0;a<N;a++){ double c=u[a]*id; if(c!=0.0) for(int b=0;b<N;b++) Iv[a][b]-=c*rowx[b]; }
    detval*=d;
    return 1;
}
static double ascent(void){
    for(int round=0;round<80;round++){
        int ch=0;
        for(int k=0;k<N;k++){ int i=(int)(xr()%N); int r=rowfix(i); if(r==-1){ return -1; } ch+=r; }
        for(int k=0;k<N;k++){ int j=(int)(xr()%N); int r=colfix(j); if(r==-1){ return -1; } ch+=r; }
        if(ch==0) break;
    }
    return detval;
}
static int BM[N][N]; static i128 bestdet=0;
static int TB[N][N]; static double TIv[N][N];
static double tabu(int steps,int ten){
    static int tb[N][N]; memset(tb,0,sizeof tb);
    double bd=detval; memcpy(TB,M,sizeof M); memcpy(TIv,Iv,sizeof Iv);
    int bi=0,bj=0; 
    for(int s=1;s<=steps;s++){
        double bs=-1e300; bi=-1; double br=0;
        for(int i=0;i<N;i++) for(int j=0;j<N;j++){
            if(i==j) continue;
            double delta=-2.0*M[i][j];
            double r=1.0+delta*Iv[j][i];
            double ar=fabs(r);
            if(ar<1e-6||!(ar==ar)) continue;
            double sc=log(ar)-1e-9*0;
            if(tb[i][j]>s && detval*ar<bd) continue;
            if(sc>bs){ bs=sc; bi=i; bj=j; br=r; }
        }
        if(bi<0) break;
        double delta=-2.0*M[bi][bj];
        double rowj[N],colx[N];
        for(int b=0;b<N;b++) rowj[b]=Iv[bj][b];
        for(int a=0;a<N;a++) colx[a]=Iv[a][bi];
        M[bi][bj]+=(int)delta;
        double f=delta/br;
        for(int a=0;a<N;a++){ double c=f*colx[a]; if(c!=0.0) for(int b=0;b<N;b++) Iv[a][b]-=c*rowj[b]; }
        detval*=br;
        if(detval<0) detval=-detval;
        tb[bi][bj]=s+ten+(int)(xr()%7);
        if(fabs(detval)>bd){ bd=fabs(detval); memcpy(TB,M,sizeof M); memcpy(TIv,Iv,sizeof Iv); }
    }
    memcpy(M,TB,sizeof M); memcpy(Iv,TIv,sizeof Iv); detval=bd;
    return bd;
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):60.0;
    int kickmax = argc>3?(int)atoi(argv[3]):5;
    int tfreq = argc>4?(int)atoi(argv[4]):3;
    int ten = argc>5?(int)atoi(argv[5]):7;
    int tsteps = argc>6?(int)atoi(argv[6]):250;
    rs = argc>2?strtoull(argv[2],0,10):987654321ULL;
    for(int i=0;i<50;i++) xr();
    t0=now();
    mkrand();
    int loaded=0;
    FILE*f=fopen("solution.txt","r");
    if(f){ int ok=1; int tmp[N][N];
        for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&tmp[i][j])!=1) ok=0;
        fclose(f); if(ok){ memcpy(M,tmp,sizeof M); loaded=1; } }
    long iter=0;
    while(now()-t0<tlim){
        iter++;
        detval=inv_compute(M,Iv);
        if(detval==0.0||!(detval==detval)){ mkrand(); detval=inv_compute(M,Iv); continue; }
        if(detval<0){ detval=-detval; for(int j=1;j<N;j++) M[0][j]=-M[0][j]; detval=inv_compute(M,Iv); if(detval<0) detval=-detval; }
        if(ascent()<0){ mkrand(); continue; }
        if((iter%tfreq)==0){ if(tabu(tsteps,ten)<0){ mkrand(); continue;} if(ascent()<0){ mkrand(); continue;} }
        i128 d=bareiss(M); if(d<0)d=-d;
        if(d>bestdet){ bestdet=d; memcpy(BM,M,sizeof M); savebest(); char buf[64]; printf("best %s t=%.1f it=%ld\n",detstr(d,buf),now()-t0,iter); fflush(stdout); }
        /* next start */
        if(loaded && iter==1){ /* keep best */ }
        if(ur()<0.90 && bestdet>0){ memcpy(M,BM,sizeof M);
            int kk=1+(int)(xr()%kickmax);
            for(int q=0;q<kk;q++){int i=(int)(xr()%N),j=(int)(xr()%N); if(i!=j) M[i][j]=-M[i][j];}
        } else mkrand();
    }
    printf("FINAL ");
    char buf[64]; printf("%s\n",detstr(bestdet,buf));
    return 0;
}

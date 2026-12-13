#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 660
static int N=650;
static int C[MAXN][MAXN];
static int x[MAXN];
static long long g[MAXN], E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void buildC(void){
  static int L[MAXN]; for(int d=1;d<=N;d++) L[d]=N/d;
  for(int d=1;d<=N;d++){ int l=L[d]+1;
    for(int j=1;j*d<=N;j++) for(int j2=1;j2*d<=N;j2++){
      int n=j*d,n2=j2*d; if(n==n2) continue; int mx=j>j2?j:j2; C[n][n2]+=l-mx; } }
}
static long long directE(void){ long long e=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}} return e; }

/* generic ising minimizer on matrix A (M x M, zero diag), variables v[1..M] */
static int M;
static int (*A)[MAXN];
static int v[MAXN], vbest[MAXN];
static long long gg[MAXN], EE, EEbest;
static void recompute_r(void){
  for(int i=1;i<=M;i++){ long long s=0; for(int j=1;j<=M;j++) s+=(long long)A[i][j]*v[j]; gg[i]=s; }
  EE=0; for(int i=1;i<=M;i++) EE+=(long long)v[i]*gg[i];
}
static inline void flipr(int i){ long long vi=v[i]; v[i]=-vi; EE+=-4*vi*gg[i]; for(int j=1;j<=M;j++) gg[j]-=2*vi*A[j][i]; }
static void descend_r(void){
  for(;;){
    long long bd=0; int bi=0;
    for(int i=1;i<=M;i++){ long long d=-4*(long long)v[i]*gg[i]; if(d<bd){bd=d;bi=i;} }
    if(bi){ flipr(bi); continue; }
    long long b2=0; int ai=0,aj=0;
    for(int i=1;i<=M;i++){ long long base=-4*(long long)v[i]*gg[i];
      for(int j=i+1;j<=M;j++){ long long d=base-4*(long long)v[j]*gg[j]+8*(long long)v[i]*v[j]*A[i][j];
        if(d<b2){b2=d;ai=i;aj=j;} } }
    if(ai){ flipr(ai); flipr(aj); continue; }
    break;
  }
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+88172645463325252ULL:999; if(!rs)rs=1;
  int lev=argc>2?atoi(argv[2]):1;
  const char*out=argc>3?argv[3]:"/work/red.txt";
  int iters=argc>4?atoi(argv[4]):20000;
  int kick=argc>5?atoi(argv[5]):6;
  buildC();
  int pw=1<<lev; M=(N+pw-1)/pw;
  static int idx[MAXN], sgn[MAXN];
  for(int n=1;n<=N;n++){ int s=1,t=n; for(int k=0;k<lev;k++){ int c=(t+1)/2; if(c&1) s=-s; t=c; } idx[n]=t; sgn[n]=s; }
  A=malloc(sizeof(int)*MAXN*MAXN); memset(A,0,sizeof(int)*MAXN*MAXN);
  for(int n=1;n<=N;n++) for(int m=1;m<=N;m++) if(n!=m) A[idx[n]][idx[m]] += sgn[n]*sgn[m]*C[n][m];
  for(int i=1;i<=M;i++) v[i]=rnd()&1?1:-1;
  recompute_r(); descend_r(); EEbest=EE; memcpy(vbest,v,sizeof(v));
  fprintf(stderr,"M=%d start EE=%lld\n",M,EE);
  int hlen=100; long long *hist=malloc(sizeof(long long)*hlen); for(int i=0;i<hlen;i++) hist[i]=EEbest+1000; int pos=0;
  static int vcur[MAXN]; 
  for(int it=0;it<iters;it++){
    memcpy(vcur,v,sizeof(v)); long long Ecur=EE;
    int k=1+rnd()%kick; for(int q=0;q<k;q++) flipr(1+rnd()%M);
    descend_r();
    if(EE<EEbest){ EEbest=EE; memcpy(vbest,v,sizeof(v)); }
    int acc=(EE<=hist[pos])||(EE<=Ecur);
    if(!acc){ memcpy(v,vcur,sizeof(v)); recompute_r(); }
    hist[pos]=EE; pos++; if(pos>=hlen)pos=0;
  }
  /* map back to x */
  memcpy(v,vbest,sizeof(v));
  for(int n=1;n<=N;n++) x[n]=sgn[n]*v[idx[n]];
  long long Efull=directE();
  fprintf(stderr,"full E=%lld\n",Efull);
  FILE*f=fopen(out,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  printf("%lld\n",Efull);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef NN
#define NN 178
#endif
#define N NN
static signed char a[N], besta[N], curb[N];
static int C[N];
static long long E, bestE, curE;
static const char *out;
static int loaded=0;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned)m); }
static inline double rnd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static void compute_all(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static void save_best(void){ FILE*f=fopen(out,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static inline void flip_do(int i){
  int ai=a[i]; int kmax=i>N-1-i?i:N-1-i;
  for(int k=1;k<=kmax;k++){
    int d=0;
    if(i+k<N) d-=2*ai*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*ai;
    C[k]+=d;
  }
  a[i]=(signed char)(-ai);
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}
static void deltas1(long long *de){
  for(int i=0;i<N;i++){
    int L=i<N-1-i?i:N-1-i; int r=0,s=0;
    for(int m=1;m<=L;m++){ int am=a[i+m],bm=a[i-m]; r+=C[m]*(am+bm); s+=am*bm; }
    for(int m=L+1;m<=i;m++) r+=C[m]*a[i-m];
    for(int m=L+1;m<=N-1-i;m++) r+=C[m]*a[i+m];
    de[i]=(long long)(-4*a[i]*r+8*s)+4*(N-1);
  }
}
static long long de[N];
static void descent(void){ /* steepest descent to local min */
  for(;;){
    deltas1(de);
    long long bd=0; int bi=-1;
    for(int i=0;i<N;i++) if(de[i]<bd){ bd=de[i]; bi=i; }
    if(bi<0) return;
    flip_do(bi);
  }
}
int main(int argc,char**argv){
  long long seed=atoll(argv[1]); long long iters=atoll(argv[2]);
  int kmin=atoi(argv[3]), kmax=atoi(argv[4]); double Temp=atof(argv[5]); out=argv[6];
  rs=0x9E3779B97F4A7C15ULL^(unsigned long long)(seed*6364136223846793005ULL+1442695040888963407ULL);
  for(int i=0;i<50;i++) xr();
  bestE=1LL<<60;
  { FILE*f=fopen(out,"r");
    if(f){ int cnt=0,ch; signed char tmp[N];
      while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<N) tmp[cnt]=(ch=='+')?1:-1; cnt++; } }
      fclose(f); if(cnt==N){ memcpy(a,tmp,N); compute_all(); if(E<bestE){bestE=E; memcpy(besta,a,N); loaded=1;} } } }
  if(loaded){ memcpy(a,besta,N); compute_all(); }
  else { for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; compute_all(); }
  descent();
  memcpy(curb,a,N); curE=E;
  if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(); }
  for(long long it=0;it<iters;it++){
    memcpy(a,curb,N);
    int k=kmin+rndi(kmax-kmin+1);
    for(int j=0;j<k;j++){ int p=rndi(N); a[p]=(signed char)-a[p]; }
    compute_all();
    descent();
    if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(); }
    long long d=E-curE;
    if(d<=0 || (Temp>0 && rnd()<exp(-(double)d/Temp))){
      memcpy(curb,a,N); curE=E;
    }
  }
  printf("%lld\n",bestE); save_best(); return 0;
}

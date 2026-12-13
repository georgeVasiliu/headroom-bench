#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef NN
#define NN 178
#endif
#define N NN
static signed char a[N];
static int C[N];
static long long E;
static signed char besta[N];
static long long bestE;
static int tabu[N];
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
static inline long long md(int *S,int s){
  int kmax=0;
  for(int t=0;t<s;t++){ int m=S[t]; int q=m>N-1-m?m:N-1-m; if(q>kmax) kmax=q; }
  long long de=0;
  for(int k=1;k<=kmax;k++){
    int dc=0;
    for(int t=0;t<s;t++){ int m=S[t];
      if(m+k<N) dc-=2*a[m]*a[m+k];
      if(m-k>=0) dc-=2*a[m-k]*a[m];
    }
    for(int t=0;t<s;t++) for(int u=t+1;u<s;u++){ if(S[u]-S[t]==k) dc+=4*a[S[t]]*a[S[u]]; }
    int nv=C[k]+dc; de+=(long long)nv*nv-(long long)C[k]*C[k];
  }
  return de;
}
static inline void ma(int *S,int s){
  int kmax=0;
  for(int t=0;t<s;t++){ int m=S[t]; int q=m>N-1-m?m:N-1-m; if(q>kmax) kmax=q; }
  for(int k=1;k<=kmax;k++){
    int dc=0;
    for(int t=0;t<s;t++){ int m=S[t];
      if(m+k<N) dc-=2*a[m]*a[m+k];
      if(m-k>=0) dc-=2*a[m-k]*a[m];
    }
    for(int t=0;t<s;t++) for(int u=t+1;u<s;u++){ if(S[u]-S[t]==k) dc+=4*a[S[t]]*a[S[u]]; }
    C[k]+=dc;
  }
  for(int t=0;t<s;t++) a[S[t]]=(signed char)-a[S[t]];
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}
static inline long long flip_delta(int i){
  long long de=0; int ai=a[i]; int kmax=i>N-1-i?i:N-1-i;
  for(int k=1;k<=kmax;k++){
    int d=0;
    if(i+k<N) d-=2*ai*a[i+k];
    if(i-k>=0) d-=2*a[i-k]*ai;
    int nv=C[k]+d; de+=(long long)nv*nv-(long long)C[k]*C[k];
  }
  return de;
}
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
static inline void ub(void){ if(E<bestE){ bestE=E; memcpy(besta,a,N); save_best(); } }

int main(int argc,char**argv){
  const char*mode=argv[1]; long long seed=atoll(argv[2]); long long total=atoll(argv[3]);
  long long runlen=atoll(argv[4]); int kmin=atoi(argv[5]),kmax=atoi(argv[6]);
  double T0=atof(argv[7]), T1=atof(argv[8]); out=argv[9];
  rs=0x9E3779B97F4A7C15ULL^(unsigned long long)(seed*6364136223846793005ULL+1442695040888963407ULL);
  for(int i=0;i<50;i++) xr();
  bestE=1LL<<60;
  { FILE*f=fopen(out,"r");
    if(f){ int cnt=0,ch; signed char tmp[N];
      while((ch=fgetc(f))!=EOF){ if(ch=='+'||ch=='-'){ if(cnt<N) tmp[cnt]=(ch=='+')?1:-1; cnt++; } }
      fclose(f); if(cnt==N){ memcpy(a,tmp,N); compute_all(); if(E<bestE){bestE=E; memcpy(besta,a,N); loaded=1;} } } }
  long long de[N]; long long done=0; int run=0;
  int isTabu = strcmp(mode,"tabu")==0;
  int isSA = strcmp(mode,"sa")==0;
  while(done<total){
    if(run==0&&!loaded) for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1;
    else if(run==0) memcpy(a,besta,N);
    else { memcpy(a,besta,N); int k=kmin+rndi(kmax-kmin+1); for(int j=0;j<k;j++){int p=rndi(N); a[p]=(signed char)-a[p];} }
    compute_all();
    long long rl = runlen; if(rl>total-done) rl=total-done;
    if(isTabu){
      memset(tabu,0,sizeof(tabu));
      int tmin=(int)T0, tmax=(int)T1;
      for(long long it=0;it<rl;it++){
        deltas1(de);
        long long bde=1LL<<60; int bi=-1;
        for(int i=0;i<N;i++){
          if(tabu[i]>it && E+de[i]>=bestE) continue;
          if(de[i]<bde){ bde=de[i]; bi=i; }
        }
        if(bi<0){ memset(tabu,0,sizeof(tabu)); continue; }
        flip_do(bi);
        tabu[bi]=(int)(it+tmin+rndi(tmax-tmin+1));
        done++; ub();
      }
    } else if(isSA){
      for(long long t=0;t<rl;t++){
        double T=T0*pow(T1/T0,(double)t/(double)rl);
        int S[2]; int s;
        if(rnd()<0.5){ S[0]=rndi(N); s=1; }
        else { S[0]=rndi(N); S[1]=rndi(N); while(S[1]==S[0]) S[1]=rndi(N); if(S[0]>S[1]){int q=S[0];S[0]=S[1];S[1]=q;} s=2; }
        long long d = (s==1)?flip_delta(S[0]):md(S,s);
        if(d<=0 || rnd()<exp(-(double)d/T)){ if(s==1) flip_do(S[0]); else ma(S,s); }
        done++; ub();
      }
    } else { /* greedy descent */ }
    run++;
  }
  printf("%lld\n",bestE); save_best(); return 0;
}

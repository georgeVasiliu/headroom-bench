#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1];
static int off[N+2], M[N+1];
static int *S, *Suf;
static int ndiv[N+1]; static int divs[N+1][32];
static int doff[N+2], *dpair;
static long long C[N+1];
static long long E, bestE;
static int bestx[N+1];
static unsigned long long rngs;
static inline unsigned long long rnd64(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double rnd01(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }
static double tstart;
static inline double now(){ return (double)clock()/CLOCKS_PER_SEC-tstart; }
static void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){ M[d]=N/d; off[d]=tot; tot+=M[d]; }
  S=malloc(sizeof(int)*tot); Suf=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++) ndiv[i]=0;
  for(int d=1;d<=N;d++) for(int k=1;k<=M[d];k++){ int i=d*k; divs[i][ndiv[i]++]=d; }
  int cnt=0; doff[1]=0;
  for(int j=1;j<=N;j++){ doff[j]=cnt; cnt+=ndiv[j]; }
  doff[N+1]=cnt; dpair=malloc(sizeof(int)*cnt);
  for(int j=1;j<=N;j++) for(int t=0;t<ndiv[j];t++) dpair[doff[j]+t]=divs[j][t];
  for(int j=1;j<=N;j++){ long long c=0; for(int t=0;t<ndiv[j];t++){int d=divs[j][t]; c += M[d]-j/d+1;} C[j]=c; }
}
static void computeE(void){
  E=0;
  for(int d=1;d<=N;d++){ int t=0; int base=off[d];
    for(int m=1;m<=M[d];m++){ t+=x[d*m]; S[base+m-1]=t; E+=(long long)t*t; } }
}
static inline long long doflip(int i){
  int delta=-2*x[i]; long long de=0;
  for(int j=0;j<ndiv[i];j++){
    int d=divs[i][j]; int k=i/d; int base=off[d];
    for(int m=k;m<=M[d];m++){ int s=S[base+m-1]; de += (long long)(2*delta*s+4); S[base+m-1]=s+delta; }
  }
  x[i]=-x[i]; E+=de; return de;
}
static void savebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"E=%lld t=%.1f\n",bestE,now());
}
static inline void updbest(void){ if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); } }
static void allDelta(long long *D){
  for(int d=1;d<=N;d++){ int base=off[d]; int s=0;
    for(int m=M[d];m>=1;m--){ s+=S[base+m-1]; Suf[base+m-1]=s; } }
  for(int j=1;j<=N;j++){
    long long a=0;
    for(int t=doff[j];t<doff[j+1];t++){ int d=dpair[t]; a += Suf[off[d]+j/d-1]; }
    D[j] = 2*(-2*(long long)x[j])*a + 4*C[j];
  }
}
static void descend(void){
  long long D[N+1]; int improved=1;
  while(improved){ improved=0;
    allDelta(D);
    int perm[N+1]; for(int i=1;i<=N;i++) perm[i]=i;
    for(int i=N;i>1;i--){ int j=rndi(i)+1; int t=perm[i];perm[i]=perm[j];perm[j]=t; }
    for(int i=1;i<=N;i++){ int j=perm[i]; if(D[j]<=0){ long long de=doflip(j); if(de<0) improved=1; } }
    updbest();
  }
}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]);
  int tenureMin=atoi(argv[2]), tenureMax=atoi(argv[3]), patience=atoi(argv[4]);
  rngs=(unsigned long long)atoll(argv[5])*2654435761ULL+88172645463325252ULL;
  tstart=(double)clock()/CLOCKS_PER_SEC;
  build(); bestE=1LL<<60;
  int haveinit=0;
  if(argc>6){ FILE*f=fopen(argv[6],"r"); if(f){ int c,k=1; while((c=fgetc(f))!=EOF&&k<=N){ if(c=='+')x[k++]=1; else if(c=='-')x[k++]=-1; } fclose(f); haveinit=1; } }
  long long D[N+1]; int tabu[N+1];
  int runs=0;
  while(now()<tlimit){
    runs++;
    if(haveinit){ haveinit=0; } else { for(int i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; }
    computeE(); updbest();
    for(int i=1;i<=N;i++) tabu[i]=0;
    descend();
    long long it=0; long long lastImp=0;
    while(now()<tlimit){
      it++;
      allDelta(D);
      int bj=-1; long long bd=0;
      for(int j=1;j<=N;j++){
        int allowed = (tabu[j]<=it) || (E+D[j]<bestE);
        if(allowed && (bj<0 || D[j]<bd)){ bj=j; bd=D[j]; }
      }
      if(bj<0){ for(int i=1;i<=N;i++) tabu[i]=0; continue; }
      doflip(bj);
      tabu[bj]=it+tenureMin+rndi(tenureMax-tenureMin+1);
      if(E<bestE){ updbest(); lastImp=it; }
      if(it-lastImp>patience){
        // perturb from best
        memcpy(x,bestx,sizeof(x)); computeE();
        for(int k=0;k<30;k++) doflip(rndi(N)+1);
        for(int i=1;i<=N;i++) tabu[i]=0;
        lastImp=it;
        descend();
      }
      if((it&1023)==0 && now()>tlimit) break;
    }
  }
  return 0;
}

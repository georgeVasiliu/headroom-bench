#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 660
static int N;
static int (*C)[MAXN];
static int x[MAXN], xbest[MAXN];
static long long w[MAXN], Ecut, Ebest;
static int tabu[MAXN];
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void buildC(void){
  static int L[MAXN];
  for(int d=1;d<=N;d++) L[d]=N/d;
  for(int d=1;d<=N;d++){ int l=L[d]+1;
    for(int j=1;j*d<=N;j++) for(int j2=1;j2*d<=N;j2++){
      int n=j*d,n2=j2*d; if(n==n2) continue; int mx=j>j2?j:j2; C[n][n2]+=l-mx; } }
}
static void recompute(void){
  for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) if(j!=i) s+=(long long)C[i][j]*x[j]; w[i]=x[i]*s; }
  Ecut=0; for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++) Ecut+=(long long)C[i][j]*x[i]*x[j];
}
static inline void doflip(int i){ long long xi=x[i]; Ecut-=2*w[i]; x[i]=-xi;
  for(int j=1;j<=N;j++) if(j!=i) w[j]-=2*xi*x[j]*C[j][i]; w[i]=-w[i]; }
static void save(const char*p){ FILE*f=fopen(p,"w"); for(int i=1;i<=N;i++) fputc(xbest[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void load(const char*p){ FILE*f=fopen(p,"r"); if(!f){fprintf(stderr,"no %s\n",p);exit(1);} int c,i=1; while(i<=N&&(c=fgetc(f))!=EOF){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); }
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10)*2654435761ULL+88172645463325252ULL:999; if(!rs)rs=1;
  N=argc>2?atoi(argv[2]):650;
  const char*out=argc>3?argv[3]:"/work/t.txt";
  const char*in=argc>4?argv[4]:0;
  long long maxit=argc>5?atoll(argv[5]):2000000;
  int pert=argc>6?atoi(argv[6]):8;
  int stucklim=argc>7?atoi(argv[7]):300;
  int tenurelo=argc>8?atoi(argv[8]):10;
  int tenurehi=argc>9?atoi(argv[9]):40;

  C=malloc(sizeof(int)*MAXN*MAXN); memset(C,0,sizeof(int)*MAXN*MAXN);
  buildC();
  if(in && *in) load(in); else for(int i=1;i<=N;i++) x[i]=rnd()&1?1:-1;
  recompute();
  Ebest=Ecut; memcpy(xbest,x,sizeof(int)*(N+1));
  fprintf(stderr,"start Ecut=%lld\n",Ecut);
  save(out);
  memset(tabu,0,sizeof(tabu));
  long long lastimp=0;
  for(long long it=1;it<=maxit;it++){
    int bi=-1; long long bw=-1LL<<62;
    for(int i=1;i<=N;i++){
      if(tabu[i]>it && !(Ecut-2*w[i] < Ebest)) continue;
      if(w[i]>bw){ bw=w[i]; bi=i; }
    }
    if(bi<0){ for(int i=1;i<=N;i++) tabu[i]=0; continue; }
    doflip(bi);
    tabu[bi]=it+tenurelo+rnd()%(tenurehi-tenurelo+1);
    if(it%200000==0){ fprintf(stderr,"it=%lld cur=%lld best=%lld\n",it,Ecut,Ebest); }
    if(Ecut<Ebest){ Ebest=Ecut; memcpy(xbest,x,sizeof(int)*(N+1)); save(out); lastimp=it; }
    else if(it-lastimp>stucklim){
      lastimp=it;
      for(int q=0;q<pert;q++) doflip(1+rnd()%N);
      memset(tabu,0,sizeof(tabu));
    }
  }
  long long SC=0; for(int i=1;i<=N;i++) SC+=C[i][i]; printf("E=%lld\n",2*Ebest+SC);
  return 0;
}

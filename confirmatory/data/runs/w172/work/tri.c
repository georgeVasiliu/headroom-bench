#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
static int32_t A[N*N]; static int8_t x[N]; static int32_t g[N]; static int32_t diag[N]; static int32_t w[N*N];
static int64_t Ecur; static uint64_t rs=88172645463325252ULL;
static inline uint64_t nextr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void buildA(){ for(int d=1;d<=N;d++){ for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){ int mx=i>j?i:j; A[(i-1)*N+(j-1)]+=(N/d-mx/d+1);} } for(int i=0;i<N;i++) diag[i]=A[i*N+i]; }
static void recompute(){ int64_t e=0; for(int i=0;i<N;i++) g[i]=0; for(int i=0;i<N;i++){ int8_t xi=x[i]; int32_t*ap=A+i*N; for(int j=0;j<N;j++) g[j]+=ap[j]*xi; } for(int i=0;i<N;i++) e+=(int64_t)x[i]*g[i]; Ecur=e; }
static inline int32_t delta(int i){ return -4*x[i]*g[i]+4*diag[i]; }
static inline void flip(int i){ int xi=x[i]; x[i]=-xi; int32_t*ap=A+i*N; for(int j=0;j<N;j++) g[j]-=2*xi*ap[j]; }
static void greedy(){ int imp=1; while(imp){ imp=0; for(int i=0;i<N;i++){ int32_t d=delta(i); if(d<0){ flip(i); Ecur+=d; imp=1; } } } }
static int pair_step(){ int64_t bd=0; int bi=-1,bj=-1;
  for(int i=0;i<N;i++){ int32_t di=delta(i); for(int j=i+1;j<N;j++){ int64_t d=(int64_t)di+delta(j)+8*(int64_t)A[i*N+j]*x[i]*x[j]; if(d<bd){bd=d;bi=i;bj=j;} } }
  if(bi<0) return 0; flip(bi); flip(bj); Ecur+=bd; return 1; }
static void localopt(){ greedy(); while(pair_step()) greedy(); }
static int64_t energy_of(int8_t*xx){ int64_t e=0; for(int d=1;d<=N;d++){ int64_t t=0; for(int i=d;i<=N;i+=d){ t+=xx[i-1]; e+=t*t; } } return e; }
static void save(const char*f,int8_t*xx){ FILE*o=fopen(f,"w"); for(int i=0;i<N;i++) fputc(xx[i]>0?'+':'-',o); fputc('\n',o); fclose(o); }
static void load(const char*f){ FILE*o=fopen(f,"r"); if(!o)return; int i=0,c; while((c=fgetc(o))!=EOF&&i<N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; } fclose(o); }
static void buildw(){ for(int i=0;i<N;i++) for(int k=0;k<N;k++) w[i*N+k]=8*A[i*N+k]*x[i]*x[k]; }
static int64_t best_triple(int*oi,int*oj,int*ok){
  buildw(); int32_t dl[N]; for(int i=0;i<N;i++) dl[i]=delta(i);
  int64_t bd=0; *oi=*oj=*ok=-1;
  for(int i=0;i<N;i++){ const int32_t*wi=w+i*N; int32_t di=dl[i];
    for(int j=i+1;j<N;j++){ const int32_t*wj=w+j*N; int32_t base=di+dl[j]+wi[j];
      const int32_t*pi=wi+j+1, *pj=wj+j+1, *pk=dl+j+1;
      int64_t best=0; int bk=-1; int m=N-j-1;
      for(int t=0;t<m;t++){ int64_t v=(int64_t)base+pk[t]+pi[t]+pj[t]; if(v<best){best=v;bk=j+1+t;} }
      if(bk>=0 && best<bd){ bd=best; *oi=i; *oj=j; *ok=bk; } } }
  return bd;
}
int main(int argc,char**argv){
  // tlim initfile outfile
  double tlim=atof(argv[1]); clock_t t0=clock();
  buildA(); load(argv[2]); recompute(); localopt();
  int64_t bestE=Ecur; save(argv[3],x);
  int oi,oj,ok; int nt=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    int64_t d=best_triple(&oi,&oj,&ok);
    if(d>=0) break;
    flip(oi); flip(oj); flip(ok); Ecur+=d; localopt(); nt++;
    if(Ecur<bestE){ bestE=Ecur; save(argv[3],x); }
  }
  printf("%ld %ld %d\n",(long)bestE,(long)energy_of(x),nt);
  return 0;
}

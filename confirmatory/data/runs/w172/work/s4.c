#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
static int32_t A[N*N]; static int8_t x[N]; static int32_t g[N]; static int32_t diag[N];
static int8_t curx[N]; static int32_t curg[N];
static int64_t Ecur,curE; static uint64_t rs;
static inline uint64_t nextr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (nextr()>>11)*(1.0/9007199254740992.0); }
static void buildA(){ for(int d=1;d<=N;d++){ for(int i=d;i<=N;i+=d) for(int j=d;j<=N;j+=d){ int mx=i>j?i:j; A[(i-1)*N+(j-1)]+=(N/d-mx/d+1);} } for(int i=0;i<N;i++) diag[i]=A[i*N+i]; }
static void recompute(){ int64_t e=0; for(int i=0;i<N;i++) g[i]=0; for(int i=0;i<N;i++){ int8_t xi=x[i]; int32_t*ap=A+i*N; for(int j=0;j<N;j++) g[j]+=ap[j]*xi; } for(int i=0;i<N;i++) e+=(int64_t)x[i]*g[i]; Ecur=e; }
static inline int32_t delta(int i){ return -4*x[i]*g[i]+4*diag[i]; }
static inline void flip(int i){ int xi=x[i]; x[i]=-xi; int32_t*ap=A+i*N; for(int j=0;j<N;j++) g[j]-=2*xi*ap[j]; }
static void greedy(){ int imp=1; while(imp){ imp=0; for(int i=0;i<N;i++){ int32_t d=delta(i); if(d<0){ flip(i); Ecur+=d; imp=1; } } } }
static int pair_step(){
  int64_t bd=0; int bi=-1,bj=-1;
  for(int i=0;i<N;i++){ int32_t di=delta(i);
    for(int j=i+1;j<N;j++){ int64_t d=(int64_t)di+delta(j)+8*(int64_t)A[i*N+j]*x[i]*x[j];
      if(d<bd){ bd=d; bi=i; bj=j; } } }
  if(bi<0) return 0;
  flip(bi); flip(bj); Ecur+=bd; return 1;
}
static void localopt(){ greedy(); while(pair_step()) greedy(); }
static int64_t energy_of(int8_t*xx){ int64_t e=0; for(int d=1;d<=N;d++){ int64_t t=0; for(int i=d;i<=N;i+=d){ t+=xx[i-1]; e+=t*t; } } return e; }
static void save(const char*f,int8_t*xx){ FILE*o=fopen(f,"w"); for(int i=0;i<N;i++) fputc(xx[i]>0?'+':'-',o); fputc('\n',o); fclose(o); }
static void load(const char*f){ FILE*o=fopen(f,"r"); if(!o)return; int i=0,c; while((c=fgetc(o))!=EOF&&i<N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; } fclose(o); }
int main(int argc,char**argv){
  // seed tlim iters1 kickmax thresh outfile initfile
  rs=strtoull(argv[1],0,10)*2654435761ULL+99991; if(!rs)rs=7;
  double tlim=atof(argv[2]); long iters1=atol(argv[3]); int kickmax=atoi(argv[4]); double thresh=atof(argv[5]);
  const char*outf=argv[6]; const char*initf=argc>7?argv[7]:"-";
  clock_t t0=clock(); buildA();
  int8_t best[N]; int64_t bestE=INT64_MAX;
  if(strcmp(initf,"-")==0){
    for(int i=0;i<N;i++) x[i]=(nextr()&1)?1:-1; recompute();
    double T=2500, cool=pow(0.02/2500.0,1.0/(double)iters1);
    for(long it=0;it<iters1;it++){ int i=nextr()%N; int32_t d=delta(i);
      if(d<=0||urand()<exp(-(double)d/T)){ flip(i); Ecur+=d; }
      T*=cool; if(T<0.02)T=0.02; }
  } else { load(initf); recompute(); }
  localopt(); curE=Ecur; memcpy(curx,x,N); memcpy(curg,g,N*sizeof(int32_t));
  bestE=curE; memcpy(best,x,N); save(outf,best);
  long rounds=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    rounds++;
    memcpy(x,curx,N); memcpy(g,curg,N*sizeof(int32_t)); Ecur=curE;
    int k=1+(int)(nextr()%(unsigned)kickmax);
    for(int t=0;t<k;t++){ int i=nextr()%N; Ecur+=delta(i); flip(i); }
    localopt();
    if(Ecur<bestE){ bestE=Ecur; memcpy(best,x,N); save(outf,best); }
    if(Ecur<=curE+thresh){ curE=Ecur; memcpy(curx,x,N); memcpy(curg,g,N*sizeof(int32_t)); }
    else if((nextr()%400)==0){
      for(int i=0;i<N;i++) x[i]=(nextr()&1)?1:-1; recompute(); localopt();
      curE=Ecur; memcpy(curx,x,N); memcpy(curg,g,N*sizeof(int32_t));
      if(curE<bestE){bestE=curE;memcpy(best,x,N);save(outf,best);} }
  }
  printf("%ld %ld %ld\n",(long)bestE,(long)energy_of(best),rounds);
  return 0;
}

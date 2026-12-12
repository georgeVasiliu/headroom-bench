#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+2];
static int64_t Aii[N+2], g[N+2], delta_[N+2];
static int *rowptr,*colidx,*val; static int nnz;
static int64_t E, bestE;
static int bestx[N+2];
static int M[N+2];
static const char*OUT;
static uint64_t rs;
static inline uint64_t rnd64(void){uint64_t z=(rs+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline double rndd(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void save(void){FILE*f=fopen(OUT,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void note(void){ if(E<bestE){bestE=E;memcpy(bestx+1,x+1,sizeof(int)*N);save();} }
static void build(void){
  for(int d=1;d<=N;d++)M[d]=N/d;
  /* count nnz */
  nnz=0; for(int i=1;i<=N;i++)for(int j=1;j<=N;j++) if(i!=j && gcdi(i,j)>1) nnz++;
  rowptr=malloc(sizeof(int)*(N+2)); colidx=malloc(sizeof(int)*nnz); val=malloc(sizeof(int)*nnz);
  int p=0;
  for(int i=1;i<=N;i++){
    rowptr[i]=p;
    for(int j=1;j<=N;j++){ if(i!=j){ int gg=gcdi(i,j); if(gg>1){
      int mx = i>j?i:j; int64_t v=0;
      for(int d=1;d<=gg;d++) if(gg%d==0){ v += M[d] - mx/d + 1; }
      colidx[p]=j; val[p]=(int)v; p++;
    }}}
  }
  rowptr[N+1]=p;
  for(int i=1;i<=N;i++){ int64_t v=0; for(int d=1;d<=i;d++) if(i%d==0) v += M[d]-i/d+1; Aii[i]=v; }
}
static void initE(void){
  memset(g,0,sizeof(g));
  for(int i=1;i<=N;i++) for(int p=rowptr[i];p<rowptr[i+1];p++) g[i]+= (int64_t)val[p]*x[colidx[p]];
  E=0; for(int i=1;i<=N;i++) E += x[i]*g[i];
  for(int i=1;i<=N;i++) delta_[i]=4*Aii[i]-4*x[i]*g[i];
}
static int64_t directE(void){ /* exact check */
  int64_t e=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(int64_t)t*t;}}
  return e;
}
static inline void flip(int i){
  int old=x[i];
  E += delta_[i];
  x[i]=-old;
  int64_t d2=-2*(int64_t)old;
  for(int p=rowptr[i];p<rowptr[i+1];p++){ int j=colidx[p]; g[j]+= (int64_t)val[p]*d2; delta_[j]=4*Aii[j]-4*x[j]*g[j]; }
  g[i] += 2*(int64_t)Aii[i]*(int64_t)(-old)*0; /* diagonal: g_i = Aii_i*x_i + off; recompute below */
  /* recompute g_i properly: off-diagonal part unchanged, diagonal changed */
  g[i] = 0; /* placeholder replaced */
  /* Actually g_i = Aii_i*x_i + sum_{j!=i} A_ij x_j ; off-diag part we track separately. Fix: */
  delta_[i]=4*Aii[i]-4*x[i]*g[i];
}
/* The above flip has a bug for g_i; use corrected version below */
static int64_t offdiag[N+2];
static void initE2(void){
  memset(g,0,sizeof(g)); memset(offdiag,0,sizeof(offdiag));
  for(int i=1;i<=N;i++) for(int p=rowptr[i];p<rowptr[i+1];p++) offdiag[i]+= (int64_t)val[p]*x[colidx[p]];
  for(int i=1;i<=N;i++) g[i]=offdiag[i]+Aii[i]*x[i];
  E=0; for(int i=1;i<=N;i++) E += x[i]*g[i];
  for(int i=1;i<=N;i++) delta_[i]=4*Aii[i]-4*x[i]*g[i];
}
static inline void flip2(int i){
  int old=x[i];
  E += delta_[i];
  x[i]=-old;
  int64_t d2=-2*(int64_t)old;
  for(int p=rowptr[i];p<rowptr[i+1];p++){ int j=colidx[p]; offdiag[j]+= (int64_t)val[p]*d2; g[j]=offdiag[j]+Aii[j]*x[j]; delta_[j]=4*Aii[j]-4*x[j]*g[j]; }
  g[i]=offdiag[i]+Aii[i]*x[i]; delta_[i]=4*Aii[i]-4*x[i]*g[i];
}
int main(int argc,char**argv){
  /* argv: mode seedfile outfile timelimit [T0] [T1] */
  int mode=atoi(argv[1]);
  const char*inf=argv[2]; OUT=argv[3]; double TL=atof(argv[4]);
  double T0=argc>5?atof(argv[5]):3.0, T1=argc>6?atof(argv[6]):0.05;
  rs=argc>7?strtoull(argv[7],0,10):1234567890123ULL;
  build();
  FILE*f=fopen(inf,"r"); if(!f){fprintf(stderr,"no seed\n");return 1;} int c,k=0;
  while((c=fgetc(f))!=EOF&&k<N) if(c=='+'||c=='-') x[++k]=(c=='-')?-1:1;
  fclose(f); if(k!=N){fprintf(stderr,"seed len %d\n",k);return 1;}
  initE2();
  int64_t dchk=directE();
  if(dchk!=E){fprintf(stderr,"MISMATCH %lld %lld\n",(long long)E,(long long)dchk);return 1;}
  bestE=E; memcpy(bestx+1,x+1,sizeof(int)*N); save();
  fprintf(stderr,"init E=%lld\n",(long long)E);
  double t_start=now();
  if(mode==0){
    long it=0; long long nacc=0;
    while(now()-t_start<TL){
      double frac=(now()-t_start)/TL; double T=T0*pow(T1/T0,frac);
      for(int s=0;s<10000;s++){
        int i=1+(int)(rndd()*N);
        int64_t dl=delta_[i];
        if(dl<=0||rndd()<exp(-(double)dl/T)){ flip2(i); nacc++; if(E<bestE) note(); }
        it++;
      }
    }
    fprintf(stderr,"SA it=%ld acc=%lld E=%lld best=%lld\n",it,nacc,(long long)E,(long long)bestE);
  } else if(mode==1){
    /* tabu search with restarts */
    int tabu[N+2]; memset(tabu,0,sizeof(tabu));
    long long it=0, bestEglobal=E; int tenure=8;
    double lastimp=now();
    int64_t curbest=E; 
    while(now()-t_start<TL){
      /* pick best allowed move */
      int bi=-1; int64_t bd=INT64_MAX;
      for(int i=1;i<=N;i++){
        if(tabu[i]>it && E+delta_[i]>=curbest) continue;
        if(delta_[i]<bd){bd=delta_[i];bi=i;}
      }
      if(bi<0){ for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;} }
      flip2(bi); it++;
      tabu[bi]=it+tenure+(int)(rndd()*4);
      if(E<bestEglobal){ bestEglobal=E; if(E<bestE) note(); lastimp=now(); }
      if(E<curbest) curbest=E;
      /* restart if stuck */
      if(now()-lastimp>1.0){
        /* random kick from best */
        memcpy(x+1,bestx+1,sizeof(int)*N);
        for(int k2=0;k2<20;k2++){ int i=1+(int)(rndd()*N); x[i]=-x[i]; }
        initE2(); memset(tabu,0,sizeof(tabu)); curbest=E; lastimp=now(); tenure=6+(int)(rndd()*10);
      }
    }
    fprintf(stderr,"tabu it=%lld E=%lld best=%lld\n",it,(long long)E,(long long)bestE);
  } else {
    /* ILS: greedy descend + kicks */
    long long it=0;
    while(now()-t_start<TL){
      /* first-improvement descent */
      int imp=1;
      while(imp){ imp=0; for(int i=1;i<=N;i++) if(delta_[i]<0){ flip2(i); imp=1; } }
      if(E<bestE) note();
      it++;
      /* kick from best */
      memcpy(x+1,bestx+1,sizeof(int)*N); initE2();
      int kk=2+(int)(rndd()*8);
      for(int k2=0;k2<kk;k2++){ int i=1+(int)(rndd()*N); flip2(i); }
    }
    fprintf(stderr,"ils it=%lld best=%lld\n",it,(long long)bestE);
  }
  /* restore best and verify */
  memcpy(x+1,bestx+1,sizeof(int)*N);
  fprintf(stderr,"final direct E=%lld\n",(long long)directE());
  return 0;
}

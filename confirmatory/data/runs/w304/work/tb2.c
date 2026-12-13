#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 650
static int32_t A[N*N];
static int32_t diag[N];
static int8_t x[N], bestx[N];
static int32_t Ax[N], dlt[N], tabuuntil[N];
static int64_t curE,best;
static inline uint32_t rnd(uint64_t*s){*s^=*s<<13;*s^=*s>>7;*s^=*s<<17;return (uint32_t)(*s>>11);}
int64_t energy(int8_t*xv){
  int64_t E=0;
  for(int d=1;d<=N;d++){int64_t t=0;for(int i=d;i<=N;i+=d){t+=xv[i-1];E+=t*t;}}
  return E;
}
void recompute(int8_t*xv){
  for(int b=0;b<N;b++){int32_t s=0;const int32_t*row=A+b*N;for(int c=0;c<N;c++)s+=row[c]*xv[c];Ax[b]=s;}
  for(int b=0;b<N;b++)dlt[b]=-4*xv[b]*Ax[b]+4*diag[b];
}
int main(int argc,char**argv){
  for(int d=1;d<=N;d++){int k=N/d;
    for(int i=1;i<=k;i++)for(int j=1;j<=k;j++){
      int w=k-(i>j?i:j)+1;
      A[(i*d-1)*N+(j*d-1)]+=w;}}
  for(int i=0;i<N;i++)diag[i]=A[i*N+i];
  const char*init=argv[1]; uint64_t seed=strtoull(argv[2],0,10); long iters=atol(argv[3]);
  int tenure=atoi(argv[4]); const char*out=argv[5]; int pk=atoi(argv[6]); long stall=atol(argv[7]);
  FILE*f=fopen(init,"r"); int c,i=0; while((c=fgetc(f))!=EOF&&i<N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} } fclose(f);
  recompute(x); curE=energy(x); best=curE; memcpy(bestx,x,N);
  memset(tabuuntil,0,sizeof(tabuuntil));
  long lastimp=0;
  for(long it=0;it<iters;it++){
    int a=-1; int32_t bd=INT32_MAX;
    for(int b=0;b<N;b++){
      int32_t dv=dlt[b];
      if(tabuuntil[b]>it && !(curE+dv<best)) continue;
      if(dv<bd){bd=dv;a=b;}
    }
    if(a<0){ for(int b=0;b<N;b++) if(dlt[b]<bd){bd=dlt[b];a=b;} }
    curE+=bd;
    int8_t v=x[a]; x[a]=-v;
    for(int b=0;b<N;b++){Ax[b]-=2*(int32_t)v*A[b*N+a]; dlt[b]=-4*x[b]*Ax[b]+4*diag[b];}
    tabuuntil[a]=it+tenure+(int32_t)(rnd(&seed)%(tenure/2+1));
    if(curE<best){best=curE;memcpy(bestx,x,N);lastimp=it;
      FILE*g=fopen(out,"w"); for(int q=0;q<N;q++)fputc(bestx[q]>0?'+':'-',g); fputc('\n',g); fclose(g);
    } else if(it-lastimp>stall){
      memcpy(x,bestx,N); lastimp=it;
      for(int q=0;q<pk;q++){int r=rnd(&seed)%N; x[r]=-x[r];}
      recompute(x); curE=energy(x);
      memset(tabuuntil,0,sizeof(tabuuntil));
    }
  }
  printf("best %lld\n",(long long)best);
  return 0;
}

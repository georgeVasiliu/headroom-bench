#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N=650;
static int *W,*g_,*Wpp;
#define Wp(p,q) W[(p)*(N+1)+(q)]
static signed char *x,*bestx;
static long long bestE=(long long)1e18,curE;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-Wpp[p]); x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++) g_[q]+=d2*Wr[q]; curE+=delta; }
static long long computeE(void){ long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
static void initg(void){ for(int p=1;p<=N;p++){int s=0;int*Wr=W+p*(N+1);for(int q=1;q<=N;q++)s+=x[q]*Wr[q];g_[p]=s;} }
static void savebest(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int B;
static int idx[64],yv[64],hv[64],uv[64];
static long long optblock(int lo){ /* optimize x[lo..lo+B-1], return improvement (<=0) */
  int n=B;
  for(int i=0;i<n;i++) idx[i]=lo+i;
  for(int i=0;i<n;i++){ int p=idx[i]; int s=g_[p]; for(int j=0;j<n;j++) s-=x[idx[j]]*Wp(p,idx[j]); hv[i]=s; }
  long long F=0;
  for(int i=0;i<n;i++){ yv[i]=x[idx[i]]; }
  for(int i=0;i<n;i++){ F += 2LL*yv[i]*hv[i]; int s=0; for(int j=0;j<n;j++) if(j!=i){ F += (long long)yv[i]*yv[j]*Wp(idx[i],idx[j]); s+=yv[j]*Wp(idx[i],idx[j]); } uv[i]=s; }
  long long bestF=F; unsigned int bestmask=0,mask=0;
  for(unsigned int t=1;t<(1u<<n);t++){
    int r=__builtin_ctz(t);
    long long dF=-4LL*yv[r]*(hv[r]+uv[r]);
    F+=dF;
    int yr=yv[r]; yv[r]=-yr;
    int pr=idx[r];
    for(int j=0;j<n;j++) if(j!=r) uv[j]+=-2*yr*Wp(idx[j],pr);
    mask^=(1u<<r);
    if(F<bestF){bestF=F;bestmask=mask;}
  }
  long long imp=bestF-((bestF>F)?0:0);
  /* recompute base F for current assignment to get improvement */
  long long baseF=0;
  for(int i=0;i<n;i++){ baseF+=2LL*x[idx[i]]*hv[i]; for(int j=0;j<n;j++) if(j!=i) baseF+=(long long)x[idx[i]]*x[idx[j]]*Wp(idx[i],idx[j]); }
  if(bestmask==0) return 0;
  for(int i=0;i<n;i++) if(bestmask>>i&1) flip(idx[i]);
  return bestF-baseF;
}
static void pass(int off,int rndorder){
  /* blocks starting at off, off+B, ... */
  int starts[1024]; int ns=0;
  for(int s=off;s+B-1<=N;s+=B) starts[ns++]=s;
  if(rndorder) for(int i=ns-1;i>0;i--){int j=rnd()%(i+1); int t=starts[i];starts[i]=starts[j];starts[j]=t;}
  for(int i=0;i<ns;i++) optblock(starts[i]);
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):12345; if(!rs)rs=88172645463325252ULL;
  B=argc>2?atoi(argv[2]):12;
  long long iters=argc>3?atoll(argv[3]):100000;
  const char*initf=argc>4?argv[4]:"";
  const char*fn=argc>5?argv[5]:"/work/blkbest.txt";
  int pert=argc>6?atoi(argv[6]):4;
  W=calloc((size_t)(N+1)*(N+1),sizeof(int)); g_=calloc(N+1,sizeof(int)); Wpp=calloc(N+1,sizeof(int));
  x=malloc(N+1);bestx=malloc(N+1);
  for(int d=1;d<=N;d++){int L=N/d;for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j;Wp(i*d,j*d)+=L-mx+1;}}
  for(int p=1;p<=N;p++)Wpp[p]=Wp(p,p);
  /* init */
  if(initf[0]){ FILE*f=fopen(initf,"r"); int i=1,c; while((c=fgetc(f))!=EOF && i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); }
  else { for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1; }
  initg(); curE=computeE();
  bestE=curE; memcpy(bestx,x,N+1); savebest(fn);
  fprintf(stderr,"init E=%lld\n",curE);
  for(long long it=0;it<iters;it++){
    int off=rnd()%B;
    /* descend with blocks until no improvement */
    long long prev=curE;
    for(int r=0;r<8;r++){ pass(off,r&1); if(curE<bestE){bestE=curE;memcpy(bestx,x,N+1);savebest(fn);fprintf(stderr,"it=%lld E=%lld\n",it,bestE);} }
    if(curE<prev) { it--; continue; } /* keep descending */
    /* perturb */
    memcpy(x,bestx,N+1); initg(); curE=computeE();
    int k=1+rnd()%pert;
    for(int t=0;t<k;t++){ int p=1+rnd()%N; flip(p); }
  }
  printf("BEST %lld score=%lld\n",bestE,1000000000LL/bestE);
  savebest(fn);
  return 0;
}

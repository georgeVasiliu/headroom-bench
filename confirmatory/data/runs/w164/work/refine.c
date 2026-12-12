#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N=650;
static int *W,*g_,*Wpp;
#define Wp(p,q) W[(p)*(N+1)+(q)]
static signed char *x,*bestx,*curx;
static long long bestE=(long long)1e18,curE;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static inline double rndd(){ return (rnd()&0xFFFFFF)*(1.0/16777216.0); }
#define TAB 40000
static double probs[TAB];
static inline void rebuild(double T){ for(int k=0;k<TAB;k++) probs[k]=exp(-(double)k/T); }
static inline int acc(int delta,double T){ if(delta<=0)return 1; if(delta<TAB) return rndd()<probs[delta]; return rndd()<exp(-(double)delta/T); }
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-Wpp[p]); x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++) g_[q]+=d2*Wr[q]; curE+=delta; }
static void initg(void){ for(int p=1;p<=N;p++){int s=0;int*Wr=W+p*(N+1);for(int q=1;q<=N;q++)s+=x[q]*Wr[q];g_[p]=s;} }
static long long computeE(void){ long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
static void descend(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int delta=-4*(x[p]*g_[p]-Wpp[p]); if(delta<0){flip(p);im=1;}}}}
static void descend2(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int xp=x[p],gp=g_[p];for(int q=p+1;q<=N;q++){int d=-4*(xp*gp-Wpp[p]+x[q]*g_[q]-Wpp[q])+8*xp*x[q]*Wp(p,q); if(d<0){flip(p);flip(q);im=1;goto nx;}} nx:;}}}
static void savebest(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  const char*initf=argv[1]; const char*fn=argv[2];
  rs=argc>3?strtoull(argv[3],0,10):1; if(!rs)rs=88172645463325252ULL;
  long long rounds=argc>4?atoll(argv[4]):1000;
  long long per=argc>5?atoll(argv[5]):300000;
  double T0=argc>6?atof(argv[6]):3000, T1=argc>7?atof(argv[7]):20;
  int pert=argc>8?atoi(argv[8]):4;
  double Tils=argc>9?atof(argv[9]):30;
  W=calloc((size_t)(N+1)*(N+1),sizeof(int)); g_=calloc(N+1,sizeof(int)); Wpp=calloc(N+1,sizeof(int));
  x=malloc(N+1);bestx=malloc(N+1);curx=malloc(N+1);
  for(int d=1;d<=N;d++){int L=N/d;for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j;Wp(i*d,j*d)+=L-mx+1;}}
  for(int p=1;p<=N;p++)Wpp[p]=Wp(p,p);
  { FILE*f=fopen(initf,"r"); int i=1,c; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); }
  initg(); curE=computeE(); descend(); descend2(); descend();
  bestE=curE; memcpy(bestx,x,N+1); memcpy(curx,x,N+1); long long curSolE=curE; savebest(fn);
  fprintf(stderr,"start E=%lld\n",bestE);
  for(long long r=0;r<rounds;r++){
    memcpy(x,curx,N+1); initg(); curE=curSolE;
    int k=1+rnd()%pert;
    for(int t=0;t<k;t++){int p=1+rnd()%N; flip(p);}
    double T=T0,cool=pow(T1/T0,1.0/per); rebuild(T);
    for(long long it=0;it<per;it++){
      int p=1+rnd()%N; int xp=x[p];
      int delta=-4*(xp*g_[p]-Wpp[p]);
      if(acc(delta,T)){ x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++)g_[q]+=d2*Wr[q]; curE+=delta; }
      T*=cool; if((it&4095)==4095) rebuild(T);
    }
    descend(); descend2(); descend();
    if(curE<bestE){ bestE=curE; memcpy(bestx,x,N+1); memcpy(curx,x,N+1); curSolE=curE; savebest(fn); fprintf(stderr,"E=%lld (r=%lld)\n",bestE,r); }
    else if(rndd()<exp(-(double)(curE-bestE)/Tils)){ memcpy(curx,x,N+1); curSolE=curE; }
  }
  printf("BEST %lld score=%lld\n",bestE,1000000000LL/bestE);
  savebest(fn);
  return 0;
}

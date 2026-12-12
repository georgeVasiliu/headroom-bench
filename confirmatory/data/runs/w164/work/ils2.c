#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N;static int DMAX;
static int *W; /* (N+1)*(N+1) */
#define Wp(p,q) W[(p)*(N+1)+(q)]
static int *g_;
static signed char *x,*bestx,*curx;
static long long bestE=(long long)1e18,curE;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static inline double rndd(){ return (rnd()&0xFFFFFF)*(1.0/16777216.0); }
#define TAB 20000
static double probs[TAB];
static inline void rebuild(double T){ for(int k=0;k<TAB;k++) probs[k]=exp(-(double)k/T); }
static inline int acc(int delta,double T){ if(delta<=0)return 1; if(delta<TAB) return rndd()<probs[delta]; return rndd()<exp(-(double)delta/T); }
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-Wp(p,p)); x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++) g_[q]+=d2*Wr[q]; curE+=delta; }
static long long computeE(void){ long long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;}} return E; }
static void initg(void){ for(int p=1;p<=N;p++){int s=0;int*Wr=W+p*(N+1);for(int q=1;q<=N;q++)s+=x[q]*Wr[q];g_[p]=s;} }
static void descend(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int delta=-4*(x[p]*g_[p]-Wp(p,p)); if(delta<0){flip(p);im=1;}}}}
static void descend2(void){ int im=1; while(im){im=0;for(int p=1;p<=N;p++){int xp=x[p],gp=g_[p];for(int q=p+1;q<=N;q++){int d=-4*(xp*gp-Wp(p,p)+x[q]*g_[q]-Wp(q,q))+8*xp*x[q]*Wp(p,q); if(d<0){flip(p);flip(q);im=1;goto nx;}} nx:;}}}
static void savebest(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  N=argc>1?atoi(argv[1]):650; DMAX=argc>8?atoi(argv[8]):650;
  rs=argc>2?strtoull(argv[2],0,10):12345; if(!rs)rs=88172645463325252ULL;
  long long total=argc>3?atoll(argv[3]):10000000;
  long long per=argc>4?atoll(argv[4]):500000;
  double T0=argc>5?atof(argv[5]):40000;
  double T1=argc>6?atof(argv[6]):100;
  const char*fn=argc>7?argv[7]:"best.txt";
  W=calloc((size_t)(N+1)*(N+1),sizeof(int));
  g_=calloc(N+1,sizeof(int));
  x=malloc(N+1);bestx=malloc(N+1);curx=malloc(N+1);
  for(int d=1;d<=DMAX;d++){int L=N/d;for(int i=1;i<=L;i++)for(int j=1;j<=L;j++){int mx=i>j?i:j;Wp(i*d,j*d)+=L-mx+1;}}
  long long done=0;int r=0;
  while(done<total){
    if(bestE==(long long)1e18 || r%3==0){ for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1; }
    else { memcpy(x,bestx,N+1); int k=1+rnd()%8; for(int t=0;t<k;t++){int p=1+rnd()%N; x[p]=-x[p];} }
    initg(); curE=computeE();
    double T=T0,cool=pow(T1/T0,1.0/per); rebuild(T);
    for(long long it=0;it<per;it++){
      int p=1+rnd()%N; int xp=x[p];
      int delta=-4*(xp*g_[p]-Wp(p,p));
      if(acc(delta,T)){ x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(N+1); for(int q=1;q<=N;q++)g_[q]+=d2*Wr[q]; curE+=delta; }
      T*=cool; if((it&4095)==4095) rebuild(T);
    }
    descend(); descend2(); descend();
    if(curE<bestE){bestE=curE;memcpy(bestx,x,N+1);savebest(fn);fprintf(stderr,"E=%lld score=%lld (r=%d)\n",bestE,1000000000LL/bestE,r);}
    done+=per; r++;
  }
  printf("N=%d BEST %lld score=%lld\n",N,bestE,1000000000LL/bestE);
  savebest(fn);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int n;
static int *W,*g_,*Wpp;
#define Wp(p,q) W[(p)*(n+1)+(q)]
static signed char *x,*bestx;
static long long bestE=(long long)1e18,curE;
static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static inline double rndd(){ return (rnd()&0xFFFFFF)*(1.0/16777216.0); }
#define TAB 40000
static double probs[TAB];
static inline void rebuild(double T){ for(int k=0;k<TAB;k++) probs[k]=exp(-(double)k/T); }
static inline int acc(int delta,double T){ if(delta<=0)return 1; if(delta<TAB) return rndd()<probs[delta]; return rndd()<exp(-(double)delta/T); }
static void flip(int p){ int xp=x[p]; int delta=-4*(xp*g_[p]-Wpp[p]); x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(n+1); for(int q=1;q<=n;q++) g_[q]+=d2*Wr[q]; curE+=delta; }
static void initg(void){ for(int p=1;p<=n;p++){int s=0;int*Wr=W+p*(n+1);for(int q=1;q<=n;q++)s+=x[q]*Wr[q];g_[p]=s;} }
static long long Efromg(void){ long long E=0; for(int p=1;p<=n;p++) E+=(long long)x[p]*g_[p]; return E; }
static void descend(void){ int im=1; while(im){im=0;for(int p=1;p<=n;p++){int delta=-4*(x[p]*g_[p]-Wpp[p]); if(delta<0){flip(p);im=1;}}}}
static void descend2(void){ int im=1; while(im){im=0;for(int p=1;p<=n;p++){int xp=x[p],gp=g_[p];for(int q=p+1;q<=n;q++){int d=-4*(xp*gp-Wpp[p]+x[q]*g_[q]-Wpp[q])+8*xp*x[q]*Wp(p,q); if(d<0){flip(p);flip(q);im=1;goto nx;}} nx:;}}}
int main(int argc,char**argv){
  const char*wf=argv[1]; n=atoi(argv[2]);
  rs=argc>3?strtoull(argv[3],0,10):12345; if(!rs)rs=88172645463325252ULL;
  long long total=argc>4?atoll(argv[4]):20000000;
  long long per=argc>5?atoll(argv[5]):300000;
  double T0=argc>6?atof(argv[6]):40000, T1=argc>7?atof(argv[7]):100;
  W=malloc(sizeof(int)*(size_t)(n+1)*(n+1)); g_=calloc(n+1,sizeof(int)); Wpp=calloc(n+1,sizeof(int));
  x=malloc(n+1);bestx=malloc(n+1);
  FILE*f=fopen(wf,"rb"); fread(W,sizeof(int),(size_t)(n+1)*(n+1),f); fclose(f);
  for(int p=1;p<=n;p++)Wpp[p]=Wp(p,p);
  const char*initf=argc>8?argv[8]:"";
  long long done=0;int r=0;
  int haveinit=0;
  if(initf[0]){FILE*f=fopen(initf,"r");int i=1,c;while((c=fgetc(f))!=EOF&&i<=n){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);initg();curE=Efromg();bestE=curE;memcpy(bestx,x,n+1);haveinit=1;}
  while(done<total){
    if(!haveinit||(r%4==0&&r>0)){for(int i=1;i<=n;i++)x[i]=(rnd()&1)?1:-1;}
    else { memcpy(x,bestx,n+1); int k=1+rnd()%6; for(int t=0;t<k;t++){int p=1+rnd()%n;x[p]=-x[p];} }
    initg(); curE=Efromg();
    double T=T0,cool=pow(T1/T0,1.0/per); rebuild(T);
    for(long long it=0;it<per;it++){
      int p=1+rnd()%n; int xp=x[p];
      int delta=-4*(xp*g_[p]-Wpp[p]);
      if(acc(delta,T)){ x[p]=-xp; int d2=2*x[p]; int*Wr=W+p*(n+1); for(int q=1;q<=n;q++)g_[q]+=d2*Wr[q]; curE+=delta; }
      T*=cool; if((it&4095)==4095) rebuild(T);
    }
    descend(); descend2(); descend();
    if(curE<bestE){bestE=curE;memcpy(bestx,x,n+1);}
    done+=per;r++;
  }
  fprintf(stderr,"QUBO best=%lld\n",bestE);
  for(int i=1;i<=n;i++) putchar(bestx[i]>0?'+':'-');
  putchar('\n');
  return 0;
}

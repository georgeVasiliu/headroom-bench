#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1];
static long long energy(void){
  long long E=0; int d,m,t;
  for(d=1;d<=N;d++){ t=0; for(m=1;m<=N/d;m++){ t+=x[m*d]; E+=(long long)t*t; } }
  return E;
}
static int P,half,pat[1024];
static void build(void){ int i; for(i=1;i<=N;i++) x[i]=pat[(i-1)%P]; }
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }
static void setbit(int j,int v){ pat[j]=v; if(half&&j<half) pat[j+half]=-v; }
static void seedfile(const char*fn){
  FILE*f=fopen(fn,"r"); int c,i=0;
  while((c=fgetc(f))!=EOF && i<N){ if(c=='+') x[++i]=1; else if(c=='-') x[++i]=-1; }
  fclose(f); for(i=0;i<P;i++) setbit(i, x[(i%N)+1]);
}
int main(int argc,char**argv){
  P=atoi(argv[1]); int iters=atoi(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
  const char*out=argv[5]; int mode=atoi(argv[6]); rs=atoi(argv[7])*2654435761ULL+12345;
  const char*infn=argc>8?argv[8]:NULL;
  int i,t;
  half = (mode==1||mode==2||mode==3)? P/2 : 0;
  int nfree = half? half : P;
  if(mode==3||mode==4){ seedfile(infn); }
  else { for(i=0;i<nfree;i++) setbit(i,(rnd64()&1)?1:-1); }
  build(); long long E=energy();
  long long bestE=E; int bestpat[1024]; memcpy(bestpat,pat,sizeof(pat));
  if(mode==2){
    long long total=1LL<<nfree;
    long long g;
    for(g=0;g<total;g++){
      for(i=0;i<nfree;i++) setbit(i, ((g>>i)&1)?1:-1);
      build(); E=energy();
      if(E<bestE){bestE=E; memcpy(bestpat,pat,sizeof(pat));}
    }
  } else {
    double l0=log(T0),l1=log(T1);
    for(t=0;t<iters;t++){
      double T=exp(l0+(l1-l0)*((double)t/iters));
      int j=(int)(rnd64()%(unsigned)nfree);
      int old=pat[j];
      setbit(j,-old);
      build();
      long long E2=energy();
      if(E2<=E || rnd01()<exp(-(double)(E2-E)/T)) E=E2;
      else setbit(j,old);
      if(E<bestE){bestE=E; memcpy(bestpat,pat,sizeof(pat));}
    }
  }
  memcpy(pat,bestpat,sizeof(pat)); build();
  FILE*f=fopen(out,"w"); for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  printf("P %d mode %d best %lld score %lld\n",P,mode,bestE,1000000000LL/bestE);
  return 0;
}

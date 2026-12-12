#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define MAXSEG 24

static int x[N+1];
static int S[5100];
static int off[N+2], nd[N+2];
static int seglo[N+1][MAXSEG], seghi[N+1][MAXSEG], nseg[N+1];
static long long E, bestE;
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void recompute(){
  for(int d=1;d<=N;d++){
    int s=0; int *Sd=&S[off[d]];
    for(int m=1;m<=nd[d];m++){ s+=x[m*d]; Sd[m]=s; }
  }
  E=0;
  for(int d=1;d<=N;d++){ int*Sd=&S[off[d]]; for(int m=1;m<=nd[d];m++) E+=(long long)Sd[m]*Sd[m]; }
}

int main(int argc,char**argv){
  const char*out = argc>1?argv[1]:"best.txt";
  long long iters = argc>2?atoll(argv[2]):1000000;
  double T0 = argc>3?atof(argv[3]):5000.0;
  double T1 = argc>4?atof(argv[4]):1.0;
  rs = argc>5?strtoull(argv[5],0,10):88172645463325252ULL;
  int nrestart = argc>6?atoi(argv[6]):1;
  if(rs==0) rs=12345678901ULL;

  int tot=0;
  for(int d=1;d<=N;d++){ off[d]=tot; nd[d]=N/d; tot+=nd[d]+1; }
  for(int p=1;p<=N;p++){
    nseg[p]=0;
    for(int d=1;d<=p;d++) if(p%d==0){
      seglo[p][nseg[p]]=off[d]+p/d; seghi[p][nseg[p]]=off[d]+nd[d]; nseg[p]++;
    }
  }
  bestE = 1LL<<60;
  long long perRestart = iters;
  for(int r=0;r<nrestart;r++){
    for(int i=1;i<=N;i++) x[i] = (rnd64()&1)?1:-1;
    recompute();
    if(E<bestE){bestE=E; save(out);}
    double logT0=log(T0), logT1=log(T1);
    for(long long it=0; it<perRestart; it++){
      double T = exp(logT0 + (logT1-logT0)*((double)it/perRestart));
      int p = 1 + (int)(rnd64()%N);
      long long k=0,Tsum=0;
      for(int s=0;s<nseg[p];s++){
        int lo=seglo[p][s], hi=seghi[p][s];
        for(int i=lo;i<=hi;i++){ k++; Tsum+=S[i]; }
      }
      long long dE = 4*(k - (long long)x[p]*Tsum);
      if(dE<=0 || urand() < exp(-(double)dE/T)){
        int xp=x[p];
        for(int s=0;s<nseg[p];s++){
          int lo=seglo[p][s], hi=seghi[p][s];
          for(int i=lo;i<=hi;i++) S[i]-=2*xp;
        }
        x[p]=-xp; E+=dE;
        if(E<bestE){ bestE=E; save(out); }
      }
    }
    
  }
  printf("BEST %lld\n", bestE);
  save(out);
  return 0;
}

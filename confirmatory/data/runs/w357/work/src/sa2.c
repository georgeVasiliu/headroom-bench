#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178

static unsigned long long s[4];
static inline unsigned long long rotl(unsigned long long x,int k){return (x<<k)|(x>>(64-k));}
static inline unsigned long long nextrand(void){
  const unsigned long long result = rotl(s[1]*5,7)*9;
  const unsigned long long t = s[1]<<17;
  s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45);
  return result;
}
static inline double urand(void){ return (double)(nextrand()>>11)*(1.0/9007199254740992.0); }
static inline int irand(int m){ return (int)((nextrand()>>33)%(unsigned long long)m); }

static int a[N+1], C[N];
static long long E;
static int best_a[N+1];
static long long bestE = (long long)1<<62;
static const char *outf;

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void compute(void){
  long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
  E=e;
}
static void savebest(void){
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static inline long long dE_of(int j,int *dc){
  int aj=a[j]; long long dE=0;
  int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){
    int s2=0;
    if(j+k<=N) s2+=a[j+k];
    if(j-k>=1) s2+=a[j-k];
    int d=-2*aj*s2; dc[k]=d;
    dE += 2*(long long)C[k]*d + (long long)d*d;
  }
  return dE;
}
static inline void apply(int j,int *dc){
  int kmax=(j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++) C[k]+=dc[k];
  a[j]=-a[j];
}
static long long descend(void){
  static int dc[N], bdc[N];
  for(;;){
    long long bd=0; int bj=-1;
    for(int j=1;j<=N;j++){ long long d=dE_of(j,dc); if(d<bd){bd=d;bj=j; memcpy(bdc,dc,sizeof(int)*N);} }
    if(bj<0) break;
    apply(bj,bdc); E+=bd;
  }
  return E;
}

int main(int argc,char**argv){
  double T0=atof(argv[1]),T1=atof(argv[2]),secs=atof(argv[3]);
  long long stepsPer=atoll(argv[4]);
  unsigned long long seed=strtoull(argv[5],0,10);
  outf=argv[6];
  double ppert=argc>7?atof(argv[7]):0.10;
  double prec=argc>8?atof(argv[8]):0.5;

  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=s[0]^0x1234567ULL; s[2]=s[0]*3+7; s[3]=s[0]^0xABCDEFULL;
  for(int i=0;i<50;i++) nextrand();
  double tstart=now();
  static double thr[4096];
  int cyc=0;
  while(1){
    if(now()-tstart>secs) break;
    if(bestE==((long long)1<<62) || urand()>prec){
      for(int i=1;i<=N;i++) a[i]=(nextrand()&1)?1:-1;
    } else {
      memcpy(a,best_a,sizeof(int)*(N+1));
      int fl=1+irand((int)(ppert*N)+1);
      for(int t=0;t<fl;t++){ int j=1+irand(N); a[j]=-a[j]; }
    }
    compute();
    int dc[N];
    double lr=log(T1/T0);
    int built=-1;
    for(long long st=0; st<stepsPer; st++){
      double T=T0*exp(lr*(double)st/(double)stepsPer);
      /* rebuild threshold table occasionally */
      if((st&1023)==0 || built<0){
        for(int d=1;d<4096;d++) thr[d]=exp(-(double)d/T);
        built=0;
      }
      int j=1+irand(N);
      long long d=dE_of(j,dc);
      if(d<=0 || (d<4096 && urand()<thr[d])){ apply(j,dc); E+=d; }
      if((st&0xFFFFF)==0 && now()-tstart>secs) break;
    }
    descend();
    cyc++;
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof(int)*(N+1)); savebest();
      fprintf(stderr,"cyc%d E=%lld F=%.4f score=%lld t=%.1f\n",cyc,bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,now()-tstart);
    }
  }
  fprintf(stderr,"cycles %d bestE %lld\n",cyc,bestE);
  return 0;
}

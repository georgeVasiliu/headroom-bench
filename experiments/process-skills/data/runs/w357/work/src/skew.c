#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define M 179
#define NB 90
static unsigned long long s[4];
static inline unsigned long long rotl(unsigned long long x,int k){return (x<<k)|(x>>(64-k));}
static inline unsigned long long nextrand(void){
  unsigned long long r=rotl(s[1]*5,7)*9; const unsigned long long t=s[1]<<17;
  s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45); return r;
}
static inline double urand(void){ return (double)(nextrand()>>11)*(1.0/9007199254740992.0); }
static inline int irand(int m){ return (int)((nextrand()>>33)%(unsigned long long)m); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static int b[NB+2], a[M+2], C[M+2];
static long long E;
static const char*outf;
static long long bestFinalE=(long long)1<<62; static int bestFinal[300];

static void expand(void){
  for(int i=1;i<=90;i++) a[i]=b[i];
  for(int i=1;i<=89;i++) a[M+1-i]=((i&1)?-1:1)*b[i];
}
static void compute(void){
  long long e=0;
  for(int k=1;k<M;k++){ int c=0; for(int i=1;i+k<=M;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c; }
  E=e;
}
static inline long long dE_of(int j){
  long long d=0; int aj=a[j]; int kmax=(j-1>M-j)?(j-1):(M-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=M) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k];
    int dc=-2*aj*s2; d+=2*(long long)C[k]*dc+(long long)dc*dc; }
  return d;
}
static inline void apply(int j){
  int aj=a[j]; int kmax=(j-1>M-j)?(j-1):(M-j);
  for(int k=1;k<=kmax;k++){ int s2=0; if(j+k<=M) s2+=a[j+k]; if(j-k>=1) s2+=a[j-k]; C[k]+=-2*aj*s2; }
  a[j]=-aj;
}
static inline void flipfree(int i){ /* flip b[i] */
  b[i]=-b[i];
  int j=M+1-i;
  apply(i);
  if(j!=i) apply(j);
}
static inline long long dEfree(int i){
  int j=M+1-i;
  long long d1=dE_of(i);
  apply(i);
  long long d2=0;
  if(j!=i){ d2=dE_of(j); apply(j); }
  /* revert */
  if(j!=i) apply(j);
  apply(i);
  return d1+d2;
}
static long long descendFree(void){
  for(;;){ long long bd=0; int bi=-1;
    for(int i=1;i<=NB;i++){ long long d=dEfree(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0) break; flipfree(bi); E+=bd; }
  return E;
}
/* evaluate best deletion: returns best E over deleting one element */
static long long evalDeletions(int *bestseq){
  long long best=(long long)1<<62;
  static int t[M+2], cc[M+2];
  for(int d=1;d<=M;d++){
    int n=0;
    for(int i=1;i<=M;i++) if(i!=d) t[++n]=a[i];
    long long e=0;
    for(int k=1;k<n;k++){ int c=0; for(int i=1;i+k<=n;i++) c+=t[i]*t[i+k]; e+=(long long)c*c; }
    if(e<best){ best=e; memcpy(bestseq+1,t+1,sizeof(int)*n); }
  }
  return best;
}
int main(int argc,char**argv){
  double secs=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10);
  outf=argv[3];
  double T0=atof(argv[4]), T1=atof(argv[5]); long long stepsPer=atoll(argv[6]);
  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=s[0]^0x1234567ULL; s[2]=s[0]*3+7; s[3]=s[0]^0xABCDEFULL;
  for(int i=0;i<50;i++) nextrand();
  double tstart=now(); long long cyc=0;
  long long bestSkew=(long long)1<<62;
  while(now()-tstart<secs){
    for(int i=1;i<=NB;i++) b[i]=(nextrand()&1)?1:-1;
    expand(); compute();
    double lr=log(T1/T0);
    for(long long st=0;st<stepsPer;st++){
      double T=T0*exp(lr*(double)st/(double)stepsPer);
      int i=1+irand(NB);
      long long d=dEfree(i);
      if(d<=0 || urand()<exp(-(double)d/T)){ flipfree(i); E+=d; }
    }
    descendFree();
    cyc++;
    if(E<bestSkew){
      bestSkew=E;
      int seq[300];
      long long be=evalDeletions(seq);
      fprintf(stderr,"skewE=%lld (F=%.3f) bestDel178=%lld (F=%.4f) score=%lld t=%.1f\n",
        bestSkew,(double)M*M/(2.0*bestSkew),be,(double)178*178/(2.0*be),15842000000LL/be,now()-tstart);
      if(be<bestFinalE){ bestFinalE=be; memcpy(bestFinal,seq,sizeof(int)*178);
        FILE*f=fopen(outf,"w"); for(int i=1;i<=178;i++) fputc(bestFinal[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
    }
  }
  fprintf(stderr,"cyc=%lld bestSkew=%lld bestDel=%lld\n",cyc,bestSkew,bestFinalE);
  return 0;
}

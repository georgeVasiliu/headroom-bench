#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#ifndef N
#define N 178
#endif
#define MAXN 200
static int n=N;
static signed char a[MAXN]; static int C[MAXN]; static signed char b[3*MAXN+10];
static inline uint64_t rnd(uint64_t *s){ uint64_t x=*s; x^=x<<13; x^=x>>7; x^=x<<17; *s=x; return x; }
static void recomputeC(){ memset(b,0,sizeof b); for(int i=0;i<n;i++) b[n+i]=a[i];
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static int energy(){ int E=0; for(int k=1;k<n;k++) E+=C[k]*C[k]; return E; }
static signed char best[MAXN]; static int bestE=1<<30;
static void savebest(const char*fn){ FILE*f=fopen(fn,"w"); if(!f)return; for(int i=0;i<n;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  uint64_t s = argc>1?strtoull(argv[1],0,10):1; if(!s)s=1;
  double tlim = argc>2?atof(argv[2]):10.0;
  const char*outf = argc>3?argv[3]:"sa_best.txt";
  double T0 = argc>4?atof(argv[4]):6.0;
  double Tend = argc>5?atof(argv[5]):0.05;
  long stepsPerCycle = argc>6?atol(argv[6]):200000;
  clock_t t0=clock();
  for(int i=0;i<n;i++) a[i]=(rnd(&s)>>40)&1?1:-1;
  recomputeC(); int E=energy();
  bestE=E; memcpy(best,a,n); savebest(outf);
  while(((double)(clock()-t0))/CLOCKS_PER_SEC < tlim){
    double T=T0;
    double cool = pow(Tend/T0, 1.0/stepsPerCycle);
    for(long st=0; st<stepsPerCycle; st++){
      int j=(int)((rnd(&s)>>33)%n);
      int aj=a[j],base=n+j,d=0;
      for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; int nk=C[k]-2*aj*t; d+=nk*nk-C[k]*C[k]; }
      if(d<=0 || (double)(rnd(&s)>>11)*0x1p-53 < exp(-d/T)){
        for(int k=1;k<n;k++){ int t=b[base+k]+b[base-k]; C[k]-=2*aj*t; }
        a[j]=-aj; b[base]=-aj; E+=d;
        if(E<bestE){bestE=E;memcpy(best,a,n);savebest(outf);fprintf(stderr,"E=%d\n",bestE);}
      }
      T*=cool;
    }
    /* reheat from best occasionally */
    if(((rnd(&s)>>33)%3)==0){ memcpy(a,best,n); for(int i=0;i<n;i++) b[n+i]=a[i]; recomputeC(); E=bestE; }
  }
  printf("BEST %d\n",bestE);
  return 0;
}

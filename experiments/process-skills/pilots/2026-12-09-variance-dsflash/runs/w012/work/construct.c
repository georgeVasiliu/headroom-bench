#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 178
static int a[N];
static long long bestE = (1LL<<62);
static int bestS[N];

static int isprime(int x){ if(x<2) return 0; for(int d=2;(long long)d*d<=x;d++) if(x%d==0) return 0; return 1; }

static long long eval(void){
  long long E=0;
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i<N-k;i++) s+=a[i]*a[i+k]; E += (long long)s*s; }
  return E;
}
static void consider(const char*tag){
  long long E=eval();
  if(E<bestE){ bestE=E; memcpy(bestS,a,sizeof(a));
    printf("best %lld from %s\n", E, tag); }
}

int main(int argc,char**argv){
  int pmax = (argc>1)?atoi(argv[1]):1200;
  for(int p=179;p<=pmax;p++){
    if(!isprime(p)) continue;
    /* Legendre sequence of length p: chi(i) for i=0..p-1, chi(0)=1 */
    signed char L[4096];
    L[0]=1;
    for(int i=1;i<p;i++) L[i] = (i==0)?1:(( (long long)i*i )%p==0?0:0);
    /* compute residues */
    {
      signed char isres[4096]; memset(isres,0,p);
      for(long long x=0;x<p;x++) isres[(x*x)%p]=1;
      for(int i=0;i<p;i++) L[i] = isres[i]?1:-1;
      L[0]=1;
    }
    for(int rot=0; rot<p; rot++){
      for(int drop=0; drop<2; drop++){
        /* take elements L[(rot+j)%p] for j=0..p-1, drop one from front or back, take first N */
        int off = rot + (drop?1:0);
        int ok=1;
        for(int i=0;i<N;i++){ int idx=(off+i)%p; a[i]=L[idx]; }
        if(ok){ char tag[64]; sprintf(tag,"legendre p=%d rot=%d drop=%d",p,rot,drop); consider(tag); }
      }
    }
  }
  printf("BEST %lld\n", bestE);
  FILE*f=fopen("/work/leg.txt","w");
  for(int i=0;i<N;i++) fputc(bestS[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}

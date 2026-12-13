#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define KMAX (N-1)

static int a[N+1];
static int C[N+1];
static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double r01(){ return (xr()>>11)*(1.0/9007199254740992.0);}

static void computeC(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; }
}
static inline long deltaFlip(int j){
  long s=0; int aj=a[j];
  int m = (j-1<N-j)?(j-1):(N-j);
  int k;
  for(k=1;k<=m;k++){ int d=a[j-k]+a[j+k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  for(k=m+1;k<=j-1;k++){ int d=a[j-k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  for(k=m+1;k<=N-j;k++){ int d=a[j+k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  return s;
}
static inline void doFlip(int j, long dE){
  int aj=a[j];
  int m = (j-1<N-j)?(j-1):(N-j);
  int k;
  for(k=1;k<=m;k++){ int d=a[j-k]+a[j+k]; C[k] += -2*aj*d; }
  for(k=m+1;k<=j-1;k++){ int d=a[j-k]; C[k] += -2*aj*d; }
  for(k=m+1;k<=N-j;k++){ int d=a[j+k]; C[k] += -2*aj*d; }
  a[j]=-aj;
  E += dE;
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 5.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  clock_t t0=clock();
  long bestE=1L<<60; int best[N+1];
  for(int i=1;i<=N;i++) a[i]= (ri(2)?1:-1);
  computeC();
  if(E<bestE){bestE=E;memcpy(best,a,sizeof(a));}
  long steps=0, acc=0;
  long itersPerTemp=30000;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>=tl) break;
    double T = 5.0*pow(0.01/5.0, el/tl);
    for(long it=0;it<itersPerTemp;it++){
      int j=1+ri(N);
      long dE=deltaFlip(j);
      if(dE<=0 || r01()<exp(-(double)dE/T)){ doFlip(j,dE); steps++; acc++; }
      if(E<bestE){bestE=E;memcpy(best,a,sizeof(a));}
    }
  }
  printf("bestE %ld steps %ld acc %ld time %.2f\n",bestE,steps,acc,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best_a.txt","w");
  for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}

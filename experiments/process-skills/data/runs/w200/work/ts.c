#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N+1]; static int C[N+1]; static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double r01(){ return (xr()>>11)*(1.0/9007199254740992.0);}
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; } }
static inline long deltaFlip(int j){
  long s=0; int aj=a[j]; int m=(j-1<N-j)?(j-1):(N-j); int k;
  for(k=1;k<=m;k++){ int d=a[j-k]+a[j+k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  for(k=m+1;k<=j-1;k++){ int d=a[j-k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  for(k=m+1;k<=N-j;k++){ int d=a[j+k]; int dk=-2*aj*d; s+= 2L*C[k]*dk + (long)dk*dk; }
  return s;
}
static inline void doFlip(int j,long dE){
  int aj=a[j]; int m=(j-1<N-j)?(j-1):(N-j); int k;
  for(k=1;k<=m;k++){ int d=a[j-k]+a[j+k]; C[k]+= -2*aj*d; }
  for(k=m+1;k<=j-1;k++){ int d=a[j-k]; C[k]+= -2*aj*d; }
  for(k=m+1;k<=N-j;k++){ int d=a[j+k]; C[k]+= -2*aj*d; }
  a[j]=-aj; E+=dE;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):5.0;
  rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=12345;
  int tenure=argc>3?atoi(argv[3]):12;
  clock_t t0=clock();
  long bestE=1L<<60; int best[N+1];
  long dEarr[N+1]; long tabuUntil[N+1];
  long it=0; long moves=0;
  // multi-start tabu search
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>=tl)break;
    for(int i=1;i<=N;i++) a[i]=(ri(2)?1:-1);
    computeC();
    for(int i=1;i<=N;i++) tabuUntil[i]=0;
    it=0;
    long runBest=E;
    while(1){
      if(((it&1023)==0)){ double e2=(double)(clock()-t0)/CLOCKS_PER_SEC; if(e2>=tl)break; }
      // evaluate all
      long bestd=1L<<60; int bestj=-1;
      for(int j=1;j<=N;j++){ long d=deltaFlip(j); dEarr[j]=d;
        if(it>=tabuUntil[j] || E+d<bestE){ if(d<bestd){bestd=d;bestj=j;} }
      }
      if(bestj<0){ // all tabu, pick best overall
        for(int j=1;j<=N;j++) if(dEarr[j]<bestd){bestd=dEarr[j];bestj=j;}
      }
      doFlip(bestj,bestd); it++; moves++;
      tabuUntil[bestj]=it+tenure+ri(tenure/2+1);
      if(E<bestE){bestE=E;memcpy(best,a,sizeof(a));}
      if(E<runBest){runBest=E;}
      // restart if stuck too long
      if(it> 20000) break;
    }
  }
  printf("bestE %ld moves %ld time %.2f\n",bestE,moves,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best_a.txt","w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}

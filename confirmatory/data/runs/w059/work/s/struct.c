#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int a[N];
static long long E;
static int best_a[N]; static long long bestE;

static long long evalE(void){
  long long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}
  return e;
}
static int legsym(int i,int p){
  if(i==0) return 1;
  long long b=i%p,e=(p-1)/2,res=1;
  while(e){ if(e&1) res=res*b%p; b=b*b%p; e>>=1; }
  return (res==1)?1:-1;
}
static void consider(void){
  E=evalE();
  if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof(a));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
int main(int argc,char**argv){
  int primes[]={179,173,167,163,157,151,149,139,137,131,127,113,109,107,103,101,97,89,83,79,73,71,67,61,59,53,47,43,41,37,31,29,23,19,17,13,11,7,5,3};
  int np=sizeof(primes)/sizeof(int);
  bestE=(long long)1<<62;
  int L[256];
  long long cnt=0;
  double t0=(double)clock()/CLOCKS_PER_SEC;
  for(int ip=0;ip<np;ip++){
    int p=primes[ip];
    for(int i=0;i<p;i++) L[i]=legsym(i,p);
    for(int r=0;r<p;r++) for(int sgn=0;sgn<2;sgn++){
      int s=sgn?-1:1;
      /* periodic continuation */
      for(int i=0;i<N;i++) a[i]=s*L[(i+r)%p];
      consider(); cnt++;
      if(p<N){
        /* constant tail variants */
        for(int cv=-1;cv<=1;cv+=2){
          for(int i=0;i<p;i++) a[i]=s*L[(i+r)%p];
          for(int i=p;i<N;i++) a[i]=cv;
          consider(); cnt++;
        }
      }
    }
    if(p==179){
      /* all single deletions */
      for(int r=0;r<p;r++) for(int sgn=0;sgn<2;sgn++) for(int del=0;del<p;del++){
        int s=sgn?-1:1; int t=0;
        for(int i=0;i<p;i++){ if(i==del) continue; if(t<N) a[t++]=s*L[(i+r)%p]; }
        consider(); cnt++;
      }
    }
  }
  fprintf(stderr,"struct cnt=%lld bestE=%lld time=%.2f\n",cnt,bestE,(double)clock()/CLOCKS_PER_SEC-t0);
  FILE*f=fopen("/work/s/structbest.txt","w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}

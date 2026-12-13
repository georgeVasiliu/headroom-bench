#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178

static long long energy(const int*a,int n){
  long long E=0;
  for(int k=1;k<n;k++){ long long s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; E+=s*s; }
  return E;
}
static void dump(const int*a,int n,const char*name,long long E){
  printf("%-28s E=%lld score=%lld F=%.3f\n",name,E,15842000000LL/E, (double)n*n/(2.0*E));
  FILE*f=fopen("/work/seeds.txt","a");
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fprintf(f,"  %s\n",name); fclose(f);
}
static int isprime(int p){ if(p<2)return 0; for(int d=2;d*d<=p;d++) if(p%d==0) return 0; return 1; }
static int leg(int i,int p){ /* Legendre symbol, 0 -> +1 */
  if(i%p==0) return 1;
  long long r=1,x=i%p; int e=(p-1)/2;
  /* Euler criterion */
  long long y=1; for(int k=0;k<e;k++) y=(y*x)%p;
  return (y==1)?1:-1;
}
int main(void){
  int a[N],b[N],best_v=0; long long bestE=1LL<<62;
  /* Legendre p=179, all rotations, drop last element */
  int p=179; int L[179];
  for(int i=0;i<p;i++) L[i]=leg(i,p);
  for(int r=0;r<p;r++){
    for(int i=0;i<N;i++) a[i]=L[(r+i)%p];
    long long E=energy(a,N);
    if(E<bestE){bestE=E; memcpy(b,a,sizeof a); best_v=r;}
  }
  printf("best rotated-truncated Legendre p=179: E=%lld (rot %d) F=%.3f\n",bestE,best_v,178.0*178/(2.0*bestE));
  /* drop first element instead */
  bestE=1LL<<62;
  for(int r=0;r<p;r++){
    for(int i=0;i<N;i++) a[i]=L[(r+1+i)%p];
    long long E=energy(a,N);
    if(E<bestE) bestE=E;
  }
  printf("best rotated-truncated (drop first) p=179: E=%lld\n",bestE);
  /* full p=179 energies for reference */
  bestE=1LL<<62;
  for(int r=0;r<p;r++){
    for(int i=0;i<p;i++) a[i]=L[(r+i)%p];
    long long E=energy(a,p);
    if(E<bestE) bestE=E;
  }
  printf("best rotation p=179 full: E=%lld F=%.3f\n",bestE,179.0*179/(2.0*bestE));
  /* p=89 doubled variants */
  int q=89; int M[89]; for(int i=0;i<q;i++) M[i]=leg(i,q);
  bestE=1LL<<62;
  for(int r=0;r<q;r++){
    for(int i=0;i<2*q;i++) a[i]=M[(r+i)%q];
    long long E=energy(a,2*q);
    if(E<bestE) bestE=E;
  }
  printf("p=89 doubled: E=%lld F=%.3f\n",bestE,178.0*178/(2.0*bestE));
  bestE=1LL<<62;
  for(int r=0;r<q;r++){
    for(int i=0;i<2*q;i++) a[i]=M[(r+i)%q]*((i<q)?1:-1);
    long long E=energy(a,2*q);
    if(E<bestE) bestE=E;
  }
  printf("p=89 doubled alt: E=%lld F=%.3f\n",bestE,178.0*178/(2.0*bestE));
  /* Rudin-Shapiro length 178? skip */
  /* save best rotated-truncated */
  for(int i=0;i<N;i++) a[i]=L[(best_v+i)%179];
  FILE*f=fopen("/work/seed_leg.txt","w");
  for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  /* recompute & print */
  long long E=energy(a,N);
  printf("seed_leg E=%lld score=%lld\n",E,15842000000LL/E);
  return 0;
}

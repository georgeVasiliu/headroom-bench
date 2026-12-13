#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 178
static int a[N+1];
long energy(int*a){ long E=0; for(int k=1;k<N;k++){int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; E+=(long)c*c;} return E; }
int main(){
  // Legendre sequence mod 179
  int p=179;
  int q[180];
  for(int i=0;i<p;i++) q[i]=0;
  for(long x=1;x<p;x++) q[(x*x)%p]=1;
  for(int i=1;i<=N;i++) a[i]= q[i]?1:-1;
  long E=energy(a); printf("legendre p=179 E=%ld F=%.3f\n",E, (double)N*N/(2.0*E));
  // negated
  for(int i=1;i<=N;i++) a[i]=-a[i];
  E=energy(a); printf("legendre neg E=%ld\n",E);
  // random
  srand(1); long best=1e18;
  for(int t=0;t<2000;t++){ for(int i=1;i<=N;i++) a[i]= (rand()&1)?1:-1; E=energy(a); if(E<best)best=E;}
  printf("random best of 2000: E=%ld F=%.3f\n",best,(double)N*N/(2.0*best));
  return 0;
}

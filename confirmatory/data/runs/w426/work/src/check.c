#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#define NMAX 256
static int n=178; static signed char a[NMAX]; static int C[NMAX]; static int E;
static void compute_all(void){E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}}
static inline int deltaE(int i){
    int ai=a[i]; int s=0;
    int lo = i < n-1-i ? i : n-1-i;
    for(int k=1;k<=lo;k++){int d=-2*ai*(a[i-k]+a[i+k]);int c=C[k];s+=c*d*2+d*d;}
    for(int k=lo+1;k<=i;k++){int d=-2*ai*a[i-k];int c=C[k];s+=c*d*2+d*d;}
    for(int k=lo+1;i+k<n;k++){int d=-2*ai*a[i+k];int c=C[k];s+=c*d*2+d*d;}
    return s;}
static inline void do_flip(int i){
    int ai=a[i];int lo = i < n-1-i ? i : n-1-i;
    for(int k=1;k<=lo;k++) C[k]+= -2*ai*(a[i-k]+a[i+k]);
    for(int k=lo+1;k<=i;k++) C[k]+= -2*ai*a[i-k];
    for(int k=lo+1;i+k<n;k++) C[k]+= -2*ai*a[i+k];
    a[i]=-ai;}
int main(){
  srand(1);
  for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1;
  compute_all(); int E0=E;
  for(int t=0;t<20000;t++){
    int i=rand()%n; int d=deltaE(i);
    do_flip(i); int oldE=E; compute_all();
    if(E-oldE!=d){printf("MISMATCH at t=%d i=%d d=%d actual=%d\n",t,i,d,E-oldE);return 1;}
  }
  printf("OK E0=%d E=%d\n",E0,E);
  return 0;}

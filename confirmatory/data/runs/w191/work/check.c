#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
static signed char a[N]; static int c[N];
static long long energy_of(const signed char *x){long long E=0;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=x[i]*x[i+k];E+=(long long)s*s;}return E;}
static void compute_c(void){for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];c[k]=s;}}
static inline int delta_flip(int i){
  int lo=i<N-1-i?i:N-1-i, hi=i<N-1-i?N-1-i:i; int S1=0,S2=0;
  for(int k=1;k<=lo;k++){int s=a[i+k]+a[i-k];S1+=c[k]*s;S2+=s*s;}
  for(int k=lo+1;k<=hi;k++){int s=(i+k<N)?a[i+k]:a[i-k];S1+=c[k]*s;S2+=s*s;}
  return -4*(int)a[i]*S1+4*S2;
}
static inline void apply_flip(int i){
  int lo=i<N-1-i?i:N-1-i, hi=i<N-1-i?N-1-i:i; int ai=a[i];
  for(int k=1;k<=lo;k++) c[k]+= -2*ai*(a[i+k]+a[i-k]);
  for(int k=lo+1;k<=hi;k++) c[k]+= -2*ai*((i+k<N)?a[i+k]:a[i-k]);
  a[i]=-ai;
}
int main(){
  srand(1);
  for(int i=0;i<N;i++) a[i]=(rand()&1)?1:-1;
  compute_c();
  long long E=energy_of(a); long long Es=0; for(int k=1;k<N;k++) Es+=(long long)c[k]*c[k];
  printf("E=%lld from c: %lld\n",E,Es);
  for(int t=0;t<2000;t++){
    int i=rand()%N;
    int d=delta_flip(i);
    apply_flip(i);
    long long E2=energy_of(a);
    long long E3=0; for(int k=1;k<N;k++) E3+=(long long)c[k]*c[k];
    if(E2!=E+d || E3!=E2){printf("MISMATCH t=%d i=%d d=%d E=%lld E2=%lld E3=%lld\n",t,i,d,E,E2,E3);return 1;}
    E=E2;
  }
  printf("OK E=%lld\n",E);
  return 0;
}

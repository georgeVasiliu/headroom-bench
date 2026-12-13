#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 178
static int a[N];
static long long Efull(int *x){ long long E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=x[i]*x[i+k]; E+=(long long)c*c;} return E;}
int main(){
  srand(7);
  for(int i=0;i<N;i++) a[i]= (rand()&1)?1:-1;
  long long E0=Efull(a);
  for(int j=0;j<N;j++){
    a[j]=-a[j]; long long E1=Efull(a); a[j]=-a[j];
    printf("%d %lld\n", j, E1-E0);
  }
  fprintf(stderr,"E0=%lld\n",E0);
  return 0;
}

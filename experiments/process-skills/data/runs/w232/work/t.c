#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
static int n=178;
static int8_t a[202]; static int32_t C[202],T[202];
static long long energy(void){long long e=0;for(int k=1;k<n;k++)e+=(long long)C[k]*C[k];return e;}
static void recompute_C(void){for(int k=1;k<n;k++){int32_t s=0;for(int i=0;i+k<n;i++)s+=(int32_t)a[i]*a[i+k];C[k]=s;}}
static void computeT(void){for(int j=0;j<n;j++){int32_t t=0;for(int k=1;k<=j;k++)t+=(int32_t)a[j-k]*C[k];for(int k=1;k<n-j;k++)t+=(int32_t)a[j+k]*C[k];T[j]=t;}}
static int32_t deltaE(int j){int m=j<n-1-j?j:n-1-j;return -4*(int32_t)a[j]*T[j]+4*(n-1)+8*m;}
static void flip(int j){int aj=a[j];for(int k=1;k<=j;k++)C[k]+=-2*aj*(int32_t)a[j-k];for(int k=1;k<n-j;k++)C[k]+=-2*aj*(int32_t)a[j+k];a[j]=-aj;}
int main(){
  srand(7);
  for(int trial=0;trial<2000;trial++){
    for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1;
    recompute_C();
    for(int step=0;step<20;step++){
      long long E0=energy(); computeT();
      int j=rand()%n;
      int32_t d=deltaE(j);
      flip(j);
      long long E1=energy();
      /* also compare C with recompute */
      int32_t Cs[202]; for(int k=1;k<n;k++)Cs[k]=C[k];
      recompute_C();
      int bad=0; for(int k=1;k<n;k++) if(Cs[k]!=C[k]) bad=1;
      if(E1-E0!=d || bad){ printf("MISMATCH trial %d step %d j %d d %d actual %lld bad %d\n",trial,step,j,d,E1-E0,bad); return 1;}
      for(int k=1;k<n;k++)C[k]=Cs[k];
    }
  }
  printf("ALL OK\n"); return 0;
}

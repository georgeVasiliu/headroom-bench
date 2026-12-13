#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
static int n=178;
static int8_t a[202]; static int32_t C[202],T[202],Q[202];
static void recompute_C(void){for(int k=1;k<n;k++){int32_t s=0;for(int i=0;i+k<n;i++)s+=(int32_t)a[i]*a[i+k];C[k]=s;}}
static void computeTQ(void){for(int j=0;j<n;j++){int32_t t=0,q=0;for(int k=1;k<n;k++){int s=0;if(j>=k)s+=a[j-k];if(j+k<n)s+=a[j+k];t+=s*C[k];q+=s*s;}T[j]=t;Q[j]=q;}}
static int32_t deltaE(int j){return -4*(int32_t)a[j]*T[j]+4*Q[j];}
static void flip(int j){int aj=a[j];for(int k=1;k<=j;k++)C[k]+=-2*aj*(int32_t)a[j-k];for(int k=1;k<n-j;k++)C[k]+=-2*aj*(int32_t)a[j+k];a[j]=-aj;}
int main(){
  srand(7); int bad=0;
  for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1;
  recompute_C();
  for(int step=0;step<3000;step++){
    computeTQ();
    long long E0=0; for(int k=1;k<n;k++)E0+=(long long)C[k]*C[k];
    for(int j=0;j<n;j++){
      long long E1=0; int8_t b[202]; for(int i=0;i<n;i++)b[i]=a[i]; b[j]=-b[j];
      for(int k=1;k<n;k++){long long c=0;for(int i=0;i+k<n;i++)c+=b[i]*b[i+k];E1+=c*c;}
      if(E1-E0!=deltaE(j)){printf("BAD step %d j %d d %d act %lld\n",step,j,deltaE(j),E1-E0);if(++bad>5)return 1;}
    }
    int j=rand()%n; flip(j);
  }
  printf("ALL OK\n");return 0;
}

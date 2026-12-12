#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
static int n=178;
static int8_t a[202]; static int32_t C[202],T[202];
static void recompute_C(void){for(int k=1;k<n;k++){int32_t s=0;for(int i=0;i+k<n;i++)s+=(int32_t)a[i]*a[i+k];C[k]=s;}}
static void computeT(void){for(int j=0;j<n;j++){int32_t t=0;for(int k=1;k<=j;k++)t+=(int32_t)a[j-k]*C[k];for(int k=1;k<n-j;k++)t+=(int32_t)a[j+k]*C[k];T[j]=t;}}
int main(){
  srand(7);
  for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1;
  recompute_C(); computeT();
  for(int j=0;j<n;j+=1){
    long long t=0;
    for(int k=1;k<n;k++){ int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<n)s+=a[j+k]; t += s*C[k]; }
    if(t!=T[j]){ printf("j=%d T=%d brute=%lld\n",j,T[j],t); }
  }
  /* brute energy delta check */
  for(int j=0;j<n;j++){
    long long E0=0,E1=0;
    int8_t b[202]; for(int i=0;i<n;i++)b[i]=a[i];
    for(int k=1;k<n;k++){long long c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];E0+=c*c;}
    b[j]=-b[j];
    for(int k=1;k<n;k++){long long c=0;for(int i=0;i+k<n;i++)c+=b[i]*b[i+k];E1+=c*c;}
    int m=j<n-1-j?j:n-1-j;
    int32_t d=-4*(int32_t)a[j]*T[j]+4*(n-1)+8*m;
    if(E1-E0!=d) printf("j=%d d=%d actual=%lld\n",j,d,E1-E0);
  }
  return 0;
}

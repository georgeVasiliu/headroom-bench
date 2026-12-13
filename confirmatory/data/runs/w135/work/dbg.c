#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N],C[N],E;
void recompute(){E=0;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=s*s;}}
int bruteDE(int j){int old[N];for(int k=0;k<N;k++)old[k]=a[k];a[j]=-a[j];int e2;int C2[N];int s0=0;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];s0+=s*s;}a[j]=-a[j];return s0-E;}
int formulaDE(int j){int d=0,aj=a[j];int mL=j,mR=N-1-j;int m=mL<mR?mL:mR;
 for(int k=1;k<=m;k++){int s=a[j-k]+a[j+k];if(s)d+=-4*aj*C[k]*s+16;}
 for(int k=m+1;k<=mL;k++)d+=-4*aj*C[k]*a[j-k]+4;
 for(int k=m+1;k<=mR;k++)d+=-4*aj*C[k]*a[j+k]+4;
 return d;}
int main(){srand(1);for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;recompute();
 for(int j=0;j<N;j++){int b=bruteDE(j),f=formulaDE(j);if(b!=f)printf("j=%d brute=%d formula=%d\n",j,b,f);}printf("E=%d\n",E);return 0;}

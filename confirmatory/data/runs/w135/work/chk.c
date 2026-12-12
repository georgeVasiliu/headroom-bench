#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N],C[N],dE[N],tabu[N],E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
void recompute(void){E=0;for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;E+=s*s;}}
void computeDE(void){for(int j=0;j<N;j++){int d=0,aj=a[j];int mL=j,mR=N-1-j;int m=mL<mR?mL:mR;
 for(int k=1;k<=m;k++){int s=a[j-k]+a[j+k];if(s)d+=-4*aj*C[k]*s+16;}
 for(int k=m+1;k<=mL;k++)d+=-4*aj*C[k]*a[j-k]+4;
 for(int k=m+1;k<=mR;k++)d+=-4*aj*C[k]*a[j+k]+4;dE[j]=d;}}
void applyflip(int j){int aj=a[j];for(int k=1;k<N;k++){int dl=0;if(k<=j)dl-=2*aj*a[j-k];if(j+k<N)dl-=2*aj*a[j+k];C[k]+=dl;}a[j]=-aj;}
int main(){for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;recompute();computeDE();
 int minE=E;
 for(int iter=1;iter<=200000;iter++){
  int bd=1<<30,bj=-1;
  for(int j=0;j<N;j++)if(dE[j]<bd&&tabu[j]<=iter){bd=dE[j];bj=j;}
  if(bj<0)for(int j=0;j<N;j++)if(dE[j]<bd){bd=dE[j];bj=j;}
  applyflip(bj);E+=bd;tabu[bj]=iter+7+rnd()%10;computeDE();
  int save=E; recompute(); if(save!=E){printf("MISMATCH at iter %d: tracked %d recomputed %d\n",iter,save,E);return 1;}
  if(E<minE)minE=E;
  if(iter%20000==0)printf("iter %d E=%d min=%d\n",iter,E,minE);
 }
 return 0;}

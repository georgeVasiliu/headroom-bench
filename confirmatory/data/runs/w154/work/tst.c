#include <stdio.h>
#include <stdlib.h>
#define N 178
int a[N]; int C[N];
static long long energy(){ long long e=0; for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; e+=(long long)s*s;} return e; }
static inline long long delta(int j,int*Cc){ int aj=a[j]; long long s=0; int kmax= j>(N-1-j)?j:(N-1-j); for(int k=1;k<=kmax;k++){int v=0; if(j+k<N)v+=a[j+k]; if(j-k>=0)v+=a[j-k]; s+=(long long)v*(v-aj*Cc[k]);} return 4*s; }
int main(){ srand(7); for(int i=0;i<N;i++)a[i]=(rand()&1)?1:-1;
 for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;}
 long long E=energy();
 for(int t=0;t<200;t++){ int j=rand()%N; long long d=delta(j,C); a[j]=-a[j]; long long E2=energy(); if(E2!=E+d){printf("MISMATCH j=%d %lld %lld\n",j,E2,E+d);return 1;} E=E2;
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;} }
 printf("delta OK\n"); return 0; }

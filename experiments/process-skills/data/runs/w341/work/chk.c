#include <stdio.h>
#include <stdlib.h>
#define N 178
static short a[N]; static short C[N]; static int b2[3*N]; static long long E;
static long long energy(){long long e=0;int k,i;for(k=1;k<N;k++){int c=0;for(i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long long)c*c;}return e;}
static int deltaE(int j){const int*pp=b2+N+j;int aj=a[j],d=0,k;for(k=1;k<N;k++){int s=pp[k]+pp[-k];d+=s*(4*s-4*aj*C[k]);}return d;}
int main(){int i,k;for(i=0;i<N;i++){a[i]=(rand()&1)?1:-1;b2[N+i]=a[i];}E=energy();
 for(int t=0;t<2000;t++){int j=rand()%N;int d=deltaE(j);
  int aj=a[j];const int*pp=b2+N+j;for(k=1;k<N;k++){int s=pp[k]+pp[-k];C[k]-=2*aj*s;}a[j]=-aj;b2[N+j]=-aj;E+=d;
  long long e2=energy(); if(e2!=E){printf("MISMATCH at %d: %lld vs %lld\n",t,E,e2);return 1;}}
 printf("delta OK\n");return 0;}

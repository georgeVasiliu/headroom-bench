#include <stdio.h>
#include <stdlib.h>
#define N 10
#define main dontuse
#include "ts4.c"
#undef main
int main(){
  St* s=calloc(1,sizeof(St)); s->rs=12345;
  for(int i=0;i<PS;i++) s->p[i]=0;
  for(int i=1;i<=N;i++) s->p[N+i]=(rnd(s)&1)?1:-1;
  fullRecompute(s);
  int* p=s->p;
  for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++){
    int G=0;
    for(int k=1;k<N;k++){ int ui=p[N+i+k]+p[N+i-k]; int uj=p[N+j+k]+p[N+j-k]; G+=ui*uj; }
    int m=i-j; if(m<0)m=-m;
    int pred = s->C[m] + s->R[i+j] - 2*p[N+i]*p[N+j];
    if(G!=pred) printf("i=%d j=%d G=%d pred=%d C=%d R=%d aiaj=%d\n",i,j,G,pred,s->C[m],s->R[i+j],p[N+i]*p[N+j]);
  }
  return 0;
}

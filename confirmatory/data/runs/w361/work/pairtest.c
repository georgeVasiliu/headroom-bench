#include <stdio.h>
#include <stdlib.h>
#define N 10
#define main dontuse
#include "ts4.c"
#undef main
int main(){
  St* s=calloc(1,sizeof(St)); s->rs=12345;
  for(int trial=0;trial<50;trial++){
    for(int i=0;i<PS;i++) s->p[i]=0;
    for(int i=1;i<=N;i++) s->p[N+i]=(rnd(s)&1)?1:-1;
    fullRecompute(s);
    int* p=s->p; long E0=s->E;
    for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++){
      p[N+i]=-p[N+i]; p[N+j]=-p[N+j];
      long E1=0;
      for(int k=1;k<N;k++){ int c=0; for(int q=1;q<=N-k;q++) c+=p[N+q]*p[N+q+k]; E1+=(long)c*c; }
      p[N+i]=-p[N+i]; p[N+j]=-p[N+j];
      if(E1-E0!=pairDelta(s,i,j)){ printf("BAD %d %d got %d want %ld\n",i,j,pairDelta(s,i,j),E1-E0); return 1; }
    }
  }
  printf("PAIR OK\n"); return 0;
}

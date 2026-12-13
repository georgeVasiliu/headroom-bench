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
  int* p=s->p; long E0=s->E;
  printf("a:"); for(int i=1;i<=N;i++) printf("%d ",p[N+i]); printf("\n");
  for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++){
    int G=0; for(int k=1;k<N;k++){ int ui=p[N+i+k]+p[N+i-k]; int uj=p[N+j+k]+p[N+j-k]; G+=ui*uj; }
    int inter=2*4*p[N+i]*p[N+j]*G;
    p[N+i]=-p[N+i]; p[N+j]=-p[N+j];
    long E1=0; for(int k=1;k<N;k++){ int c=0; for(int q=1;q<=N-k;q++) c+=p[N+q]*p[N+q+k]; E1+=(long)c*c; }
    p[N+i]=-p[N+i]; p[N+j]=-p[N+j];
    long brute=E1-E0;
    long pred = dE_i(s,i)+dE_i(s,j)+inter;
    if(brute!=pred) printf("i=%d j=%d brute=%ld pred=%ld dEi=%d dEj=%d inter=%d\n",i,j,brute,pred,dE_i(s,i),dE_i(s,j),inter);
  }
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 23
#define V (N*N)
int ntri; int *T;
int main(){
  int cap=60000; T=malloc(sizeof(int)*3*cap);
  int HS=1<<20; int *h=calloc(HS,sizeof(int));
  ntri=0;
  for(int p=0;p<V;p++)for(int q=0;q<V;q++){
    if(p==q)continue;
    int px=p%N,py=p/N,qx=q%N,qy=q/N;
    int sx=px+2*qx,sy=py+2*qy;
    if(sx%3||sy%3)continue;
    int r=(sy/3)*N+sx/3;
    int a=p,b=q,c=r;
    if(a>b){int t=a;a=b;b=t;}
    if(b>c){int t=b;b=c;c=t;}
    if(a>b){int t=a;a=b;b=t;}
    unsigned key=(unsigned)(a*V*V+b*V+c);
    unsigned idx=(key*2654435761u)%HS; int dup=0;
    while(h[idx]){int o=h[idx]-1;if(T[3*o]==a&&T[3*o+1]==b&&T[3*o+2]==c){dup=1;break;}idx=(idx+1)%HS;}
    if(dup)continue;
    T[3*ntri]=a;T[3*ntri+1]=b;T[3*ntri+2]=c;ntri++;h[idx]=ntri;
  }
  printf("ntri=%d\n",ntri);
  for(int i=0;i<5;i++)printf("(%d,%d,%d) ",T[3*i],T[3*i+1],T[3*i+2]);printf("\n");
  return 0;
}

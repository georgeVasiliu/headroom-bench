#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 23
int main(){
  int cnt=0;
  // count forbidden triples: for each ordered pair (P,Q), R=(P+2Q)/3
  // dedupe by storing sorted triples in a hash set
  int cap = 200000; 
  int *tri = malloc(sizeof(int)*3*cap);
  // use simple hash table
  int HS = 1<<20; int *h = calloc(HS,sizeof(int));
  memset(h,0,sizeof(int)*HS);
  int n=0;
  for(int p=0;p<N*N;p++)for(int q=0;q<N*N;q++){
    if(p==q) continue;
    int px=p%N, py=p/N, qx=q%N, qy=q/N;
    int sx=px+2*qx, sy=py+2*qy;
    if(sx%3||sy%3) continue;
    int rx=sx/3, ry=sy/3;
    int r=ry*N+rx;
    int a=p,b=q,c=r; // sort
    if(a>b){int t=a;a=b;b=t;}
    if(b>c){int t=b;b=c;c=t;}
    if(a>b){int t=a;a=b;b=t;}
    unsigned key = (unsigned)(a*529*529 + b*529 + c);
    unsigned idx = (key*2654435761u)%HS;
    int dup=0;
    while(h[idx]){
      int o=h[idx]-1;
      if(tri[3*o]==a&&tri[3*o+1]==b&&tri[3*o+2]==c){dup=1;break;}
      idx=(idx+1)%HS;
    }
    if(dup) continue;
    if(n>=cap){printf("cap exceeded\n");return 1;}
    tri[3*n]=a;tri[3*n+1]=b;tri[3*n+2]=c;n++;
    h[idx]=n;
  }
  printf("triples=%d\n",n);
  // degree stats
  int deg[529]; memset(deg,0,sizeof deg);
  for(int i=0;i<n;i++){deg[tri[3*i]]++;deg[tri[3*i+1]]++;deg[tri[3*i+2]]++;}
  int mn=1<<30,mx=0; double av=0;
  for(int i=0;i<529;i++){if(deg[i]<mn)mn=deg[i];if(deg[i]>mx)mx=deg[i];av+=deg[i];}
  printf("deg min=%d max=%d avg=%.1f\n",mn,mx,av/529);
  return 0;
}

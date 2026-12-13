#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#ifndef NN
#define NN 20
#endif
#define N NN
static int alpha_[N]; static uint32_t usedcol[N];
static long nsol=0, maxsc=-1; static int L[N][N];
static int units[32], nu=0;
static long score_of(void){
  for(int a=0;a<N;a++)for(int c=0;c<N;c++) L[a][c]=(a+c*alpha_[a])%N;
  long t=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1]) t++;
  return t;
}
static void rec(int a){
  if(a==N){ nsol++; long s=score_of(); if(s>maxsc){maxsc=s;
      printf("  sol %ld score %ld\n",nsol,s); fflush(stdout);} return; }
  for(int k=0;k<nu;k++){ int v=units[k]; int ok=1;
    for(int c=0;c<N&&ok;c++){ int val=(a+c*v)%N; if(usedcol[c]>>val&1) ok=0; }
    if(!ok) continue;
    for(int c=0;c<N;c++){ int val=(a+c*v)%N; usedcol[c]|=1u<<val; }
    alpha_[a]=v; rec(a+1);
    for(int c=0;c<N;c++){ int val=(a+c*v)%N; usedcol[c]&=~(1u<<val); }
  }
}
int main(void){
  for(int v=1;v<N;v++){ int g=1; for(int d=2;d<=v&&d<=N;d++) if(v%d==0&&N%d==0) g=d; if(g==1) units[nu++]=v; }
  memset(usedcol,0,sizeof usedcol);
  rec(0);
  printf("N=%d units=%d solutions=%ld max=%ld\n",N,nu,nsol,maxsc);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 40
static int n;
static int L[MAXN][MAXN], inv[MAXN][MAXN], pos[MAXN][MAXN];
static inline int pairt(int r1,int r2){ int c=0; for(int s=0;s<n;s++){ int t2=L[r2][inv[r1][s]]; if(t2>s && L[r2][inv[r1][t2]]==s) c++; } return c; }
int main(){ n=4; for(int r=0;r<n;r++)for(int c=0;c<n;c++) L[r][c]=(r^c);
 for(int r=0;r<n;r++)for(int s=0;s<n;s++) inv[r][s]=-1;
 for(int r=0;r<n;r++)for(int c=0;c<n;c++) inv[r][L[r][c]]=c;
 int t=0; for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++) t+=pairt(r1,r2);
 printf("t=%d\n",t);
 return 0;}

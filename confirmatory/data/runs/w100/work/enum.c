#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 12
static int n;
static int L[MAXN][MAXN];
static int colsym[MAXN][MAXN]; /* colsym[c][s] */
static long long best; static int bestL[MAXN][MAXN]; static long long cnt;
static int intercal(void){
  long long s=0;
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
    for(int c=0;c<n;c++){int x=L[a][c],y=L[b][c];for(int d=c+1;d<n;d++) if(L[a][d]==y&&L[b][d]==x) s++;}
  }
  return (int)s;
}
static void rec(int r,int c,int usedsym[MAXN]){
  if(r==n){ cnt++; int v=intercal(); if(v>best){best=v; memcpy(bestL,L,sizeof L);} return; }
  if(c==n){ int u2[MAXN]; memset(u2,0,sizeof u2); if(r+1<n) u2[L[r+1][0]]=1; rec(r+1, (r+1<n)?1:0, u2); return; }
  /* try symbols */
  int start=0;
  for(int s=start;s<n;s++){
    if(usedsym[s]||colsym[c][s]) continue;
    L[r][c]=s; usedsym[s]=1; colsym[c][s]=1;
    rec(r,c+1,usedsym);
    usedsym[s]=0; colsym[c][s]=0;
  }
}
/* reduced: first row = 0..n-1, first column = 0..n-1 */
int main(int argc,char**argv){
  n=atoi(argv[1]);
  memset(colsym,0,sizeof colsym);
  for(int c=0;c<n;c++){L[0][c]=c;colsym[c][c]=1;}
  for(int r=0;r<n;r++){L[r][0]=r; if(r>0)colsym[0][r]=1;}
  best=-1; cnt=0;
  int us[MAXN]; memset(us,0,sizeof us);
  rec(1,1,us);
  printf("n=%d reduced=%lld maxI=%lld\n",n,cnt,best);
  for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf("%d ",bestL[r][c]);printf("\n");}
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define MAXN 24
int n,L[MAXN][MAXN],T[MAXN][MAXN];
static unsigned long long rs;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>16);}
int tcalc(int r1,int r2){static int pi[MAXN],vis[MAXN];
  for(int c=0;c<n;c++)pi[L[r1][c]]=L[r2][c];
  for(int i=0;i<n;i++)vis[i]=0; int cnt=0;
  for(int i=0;i<n;i++)if(!vis[i]){int y=i,len=0;while(!vis[y]){vis[y]=1;len++;y=pi[y];}if(len==2)cnt++;}
  return cnt;}
long long total;
void fullinit(){total=0;for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){int t=tcalc(i,j);T[i][j]=T[j][i]=t;total+=t;}}
int R[3];
long long recompute(int k){ // apply-agnostic: just recompute affected, return new sum of those pairs
  long long s=0;
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++){int t=tcalc(R[a],R[b]);T[R[a]][R[b]]=T[R[b]][R[a]]=t;s+=t;}
  for(int a=0;a<k;a++)for(int x=0;x<n;x++){int f=0;for(int b=0;b<k;b++)if(R[b]==x)f=1;if(!f){int t=tcalc(R[a],x);T[R[a]][x]=T[x][R[a]]=t;s+=t;}}
  return s;}
long long affsum(int k){long long s=0;
  for(int a=0;a<k;a++)for(int b=a+1;b<k;b++)s+=T[R[a]][R[b]];
  for(int a=0;a<k;a++)for(int x=0;x<n;x++){int f=0;for(int b=0;b<k;b++)if(R[b]==x)f=1;if(!f)s+=T[R[a]][x];}
  return s;}
int r1g,c1g,c2g,r2g,r3g,modeg;
// generate a random valid move; returns 0 if none
int genmove(){
  r1g=rnd()%n; c1g=rnd()%n; c2g=rnd()%n; if(c1g==c2g)return 0;
  int x=L[r1g][c1g],y=L[r1g][c2g];
  int r2=-1;for(int r=0;r<n;r++)if(L[r][c2g]==x){r2=r;break;}
  if(r2<0||r2==r1g)return 0;
  int c3=-1;for(int c=0;c<n;c++)if(L[r2][c]==y){c3=c;break;}
  r2g=r2;
  if(c3==c1g){modeg=1;return 1;}
  int r3=-1;for(int r=0;r<n;r++)if(L[r][c3]==x){r3=r;break;}
  if(r3<0||L[r3][c1g]!=y)return 0;
  r3g=r3; modeg=2; return 1;
}
void domove(){
  if(modeg==1){R[0]=r1g;R[1]=r2g;int a=L[r1g][c1g],b=L[r1g][c2g];
    L[r1g][c1g]=b;L[r1g][c2g]=a;L[r2g][c1g]=a;L[r2g][c2g]=b;}
  else{R[0]=r1g;R[1]=r2g;R[2]=r3g;int x=L[r1g][c1g],y=L[r1g][c2g];
    L[r1g][c1g]=y;L[r1g][c2g]=x;L[r2g][c2g]=y;L[r2g][c3g_()]=x;}
}
int c3g;
void undo(){ // inverse
  if(modeg==1){R[0]=r1g;R[1]=r2g;int a=L[r1g][c1g],b=L[r1g][c2g];
    L[r1g][c1g]=b;L[r1g][c2g]=a;L[r2g][c1g]=a;L[r2g][c2g]=b;}
  else{int x=L[r1g][c2g],y=L[r1g][c1g];
    L[r1g][c1g]=x;L[r1g][c2g]=y;L[r2g][c2g]=x;L[r2g][c3g]=y;L[r3g][c3g]=x;L[r3g][c1g]=y;}
}

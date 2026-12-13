#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int A,B,C,n;
static int nb[64][6],nd[64];
static int deg[64],par[64],in[64];
static int best;
static int find(int x){while(par[x]!=x){par[x]=par[par[x]];x=par[x];}return x;}
static int cnt;
static void rec(int i,int cur){
 if(cur+n-i<=best)return;
 if(i==n){if(cur>best)best=cur;return;}
 // try include
 int ok=1;
 for(int k=0;k<nd[i];k++){int j=nb[i][k];if(j<i&&in[j]){if(deg[j]>=2){ok=0;break;}}}
 if(ok){
  // cycle check
  int f1=-1,cyc=0;
  for(int k=0;k<nd[i];k++){int j=nb[i][k];if(j<i&&in[j]){int r=find(j);if(f1<0)f1=r;else if(r==f1){cyc=1;break;}}}
  if(!cyc){
   in[i]=1;for(int k=0;k<nd[i];k++){int j=nb[i][k];if(j<i&&in[j])deg[j]++;}
   for(int k=0;k<nd[i];k++){int j=nb[i][k];if(j<i&&in[j]){int a=find(i),b=find(j);if(a!=b)par[a]=b;}}
   rec(i+1,cur+1);
   for(int k=0;k<nd[i];k++){int j=nb[i][k];if(j<i&&in[j])deg[j]--;}
   in[i]=0;
   for(int t=0;t<n;t++)par[t]=t;for(int t=0;t<=i;t++)if(in[t])for(int k=0;k<nd[t];k++){int j=nb[t][k];if(j<t&&in[j]){int a=find(t),b=find(j);if(a!=b)par[a]=b;}}
  }
 }
 rec(i+1,cur);
}
int main(int c_,char**v){
 A=atoi(v[1]);B=atoi(v[2]);C=atoi(v[3]);n=A*B*C;
 for(int x=0;x<A;x++)for(int y=0;y<B;y++)for(int z=0;z<C;z++){int i=(x*B+y)*C+z;nd[i]=0;
  int dx[6]={1,-1,0,0,0,0},dy[6]={0,0,1,-1,0,0},dz[6]={0,0,0,0,1,-1};
  for(int k=0;k<6;k++){int X=x+dx[k],Y=y+dy[k],Z=z+dz[k];if(X>=0&&X<A&&Y>=0&&Y<B&&Z>=0&&Z<C)nb[i][nd[i]++]=(X*B+Y)*C+Z;}}
 best=0;memset(in,0,sizeof(in));memset(deg,0,sizeof(deg));for(int t=0;t<n;t++)par[t]=t;
 rec(0,0);
 printf("%dx%dx%d max %d of %d = %.3f\n",A,B,C,best,n,(double)best/n);
 return 0;}

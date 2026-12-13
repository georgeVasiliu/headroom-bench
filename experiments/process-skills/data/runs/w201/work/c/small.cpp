#include <stdio.h>
#include <vector>
#include <algorithm>
using namespace std;
int n; int L[10][10];
long long best=0; int bestL[10][10];
int evalT(){
  int tot=0;
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
    int sig[10]; for(int c=0;c<n;c++) sig[L[a][c]]=L[b][c];
    int cnt=0; for(int s=0;s<n;s++) if(sig[sig[s]]==s&&sig[s]>s) cnt++;
    tot+=cnt;
  }
  return tot;
}
bool ok(int r,int c,int v){
  for(int i=0;i<c;i++) if(L[r][i]==v) return false;
  for(int i=0;i<r;i++) if(L[i][c]==v) return false;
  return true;
}
void rec(int r,int c){
  if(r==n){ int t=evalT(); if(t>best){best=t; for(int i=0;i<n;i++)for(int j=0;j<n;j++)bestL[i][j]=L[i][j];} return;}
  if(c==n){rec(r+1,0);return;}
  for(int v=0;v<n;v++) if(ok(r,c,v)){ L[r][c]=v; rec(r,c+1);}
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  // enumerate reduced latin squares: first row 0..n-1, first col 0..n-1
  for(int i=0;i<n;i++) L[0][i]=i;
  for(int i=0;i<n;i++) L[i][0]=i;
  rec(1,1);
  printf("n=%d maxT=%lld\n",n,best);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
  return 0;
}

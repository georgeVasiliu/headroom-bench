#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int N;int tri[200000][3];static int tb[400][4000];int tc[400];int in[400];int best=0;
void dfs(int pos,int cnt){
  if(pos==N){if(cnt>best)best=cnt;return;}
  if(cnt+(N-pos)<=best)return;
  int ok=1;
  for(int k=0;k<tc[pos];k++){int t=tb[pos][k];if(in[tri[t][0]]&&in[tri[t][1]]){ok=0;break;}}
  if(ok){in[pos]=1;dfs(pos+1,cnt+1);in[pos]=0;}
  dfs(pos+1,cnt);
}
int main(){
  for(N=1;N<=120;N++){
    int nt=0;
    for(int i=0;i<N;i++)for(int d=1;d<N;d++){int j=i+d,k=i+3*d;if(k<N){tri[nt][0]=i;tri[nt][1]=j;tri[nt][2]=k;nt++;}}
    for(int i=0;i<N;i++)tc[i]=0;
    for(int t=0;t<nt;t++)tb[tri[t][2]][tc[tri[t][2]]++]=t;
    memset(in,0,sizeof(in));best=0;dfs(0,0);
    printf("%d %d %.4f\n",N,best,(double)best/N);
    fflush(stdout);
  }
}

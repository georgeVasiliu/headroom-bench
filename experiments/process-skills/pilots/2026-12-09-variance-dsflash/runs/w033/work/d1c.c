#include <stdio.h>
#include <string.h>
#define N 23
int tri[3000][3]; int tb[N][300]; int tc[N];
int in[23]; int best=0; long long nodes=0;
void dfs(int pos,int cnt){
  nodes++;
  if(pos==N){ if(cnt>best){best=cnt;} return;}
  if(cnt+(N-pos)<=best) return;
  int ok=1;
  for(int k=0;k<tc[pos];k++){int t=tb[pos][k]; if(in[tri[t][0]]&&in[tri[t][1]]){ok=0;break;}}
  if(ok){ in[pos]=1; dfs(pos+1,cnt+1); in[pos]=0; }
  dfs(pos+1,cnt);
}
int main(){
  int nt=0;
  for(int i=0;i<N;i++)for(int d=1;d<N;d++){int j=i+d,k=i+3*d; if(k<N){tri[nt][0]=i;tri[nt][1]=j;tri[nt][2]=k;tb[k][tc[k]++]=nt;nt++;}}
  memset(in,0,sizeof(in)); dfs(0,0);
  printf("max1d=%d nodes=%lld\n",best,nodes);
  return 0;
}

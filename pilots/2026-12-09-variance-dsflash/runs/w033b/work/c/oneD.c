#include <stdio.h>
#include <string.h>
int n; int S[40]; int best=0; int bestS[40];
int cur;
void dfs(int pos){
  if(cur + (n-pos) <= best) return;
  if(pos==n){ if(cur>best){best=cur;memcpy(bestS,S,sizeof S);} return; }
  // try include pos
  int ok=1;
  for(int i=0;i<pos;i++) if(S[i]){
    // triple (i, j, pos) with pos = 3j-2i  => j=(pos+2i)/3
    if((pos+2*i)%3==0){ int j=(pos+2*i)/3; if(j<pos && j>i && S[j]){ok=0;break;} }
  }
  if(ok){S[pos]=1;cur++;dfs(pos+1);cur--;S[pos]=0;}
  S[pos]=0;dfs(pos+1);
}
int main(){ n=23; memset(S,0,sizeof S); dfs(0); printf("1D n=23 max=%d :",best); for(int i=0;i<n;i++)if(bestS[i])printf(" %d",i); printf("\n");
 for(int m=1;m<=23;m++){n=m;best=0;memset(S,0,sizeof S);dfs(0);printf("n=%d max=%d\n",m,best);} return 0;}

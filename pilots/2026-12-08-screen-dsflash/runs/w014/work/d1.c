#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n; int in[64]; int best=0; long long nodes=0; long long LIMIT=200000000LL;
int cur[64]; int cs=0;
void dfs(int x){
  if(x==n){ if(cs>best){best=cs; printf("best %d:",best); for(int i=0;i<cs;i++)printf(" %d",cur[i]); printf("\n"); fflush(stdout);} return;}
  if(++nodes>LIMIT) return;
  // try add x
  int ok=1;
  for(int i=0;i<cs&&ok;i++){ // x as a: x+2b=3r
    for(int j=0;j<cs;j++){ if(i==j) continue; if(x+2*cur[i]==3*cur[j]){ok=0;break;} }
  }
  for(int i=0;i<cs&&ok;i++){ // x as b: a+2x=3r
    for(int j=0;j<cs;j++){ if(i==j) continue; if(cur[i]+2*x==3*cur[j]){ok=0;break;} }
  }
  for(int i=0;i<cs&&ok;i++){ // x as r: a+2b=3x
    for(int j=0;j<cs;j++){ if(i==j) continue; if(cur[i]+2*cur[j]==3*x){ok=0;break;} }
  }
  if(ok){ cur[cs++]=x; dfs(x+1); cs--; }
  dfs(x+1);
}
int main(int c,char**v){ n=atoi(v[1]); dfs(0); printf("n=%d max=%d\n",n,best); return 0;}

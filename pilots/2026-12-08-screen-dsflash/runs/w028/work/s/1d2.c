#include <stdio.h>
#include <string.h>
static int L; static int cur[64]; static int bestn=0; static int best[64]; static int has[64];
static int ok(int j){
  has[j]=1;
  for(int k=1;j-3*k>=0;k++) if(has[j-3*k]&&has[j-k]) {has[j]=0;return 0;}
  for(int k=1;j-3*k>=0;k++) if(has[j-3*k]&&has[j-2*k]) {has[j]=0;return 0;}
  for(int k=1;j-2*k>=0 && j+k<L;k++) if(has[j-2*k]&&has[j+k]) {has[j]=0;return 0;}
  for(int k=1;j-k>=0 && j+2*k<L;k++) if(has[j-k]&&has[j+2*k]) {has[j]=0;return 0;}
  for(int k=1;j+2*k<L;k++) if(has[j+k]&&has[j+3*k]) {has[j]=0;return 0;}
  for(int k=1;j+3*k<L;k++) if(has[j+2*k]&&has[j+3*k]) {has[j]=0;return 0;}
  has[j]=0;return 1;
}
static void dfs(int j,int cnt){
  if(cnt+(L-j)<=bestn) return;
  if(j==L){ if(cnt>bestn){bestn=cnt; memcpy(best,cur,sizeof(int)*L);} return;}
  if(ok(j)){cur[j]=1;has[j]=1;dfs(j+1,cnt+1);has[j]=0;cur[j]=0;}
  dfs(j+1,cnt);
}
int main(int argc,char**argv){ L=atoi(argv[1]); memset(has,0,sizeof(has)); dfs(0,0);
  printf("%d",bestn); for(int i=0;i<L;i++) if(best[i]) printf(" %d",i); printf("\n"); }

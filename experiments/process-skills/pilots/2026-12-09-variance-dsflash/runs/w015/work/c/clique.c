#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int n;
static int pos_[2000][24];
/* generate all fixed-point-free involutions */
int cand[2000][24]; int ncand=0;
int perm[24];
void gen(int i){
  if(i==n){ memcpy(cand[ncand++],perm,n*sizeof(int)); return;}
  if(perm[i]!=-1){ gen(i+1); return;}
  for(int j=i+1;j<n;j++) if(perm[j]==-1){ perm[i]=j;perm[j]=i; gen(i+1); perm[i]=-1;perm[j]=-1;}
}
int compat(int a,int b){ /* sigma = cand[b] o cand[a]^{-1} ; check FPPI */
  for(int x=0;x<n;x++){
    int s=cand[b][ pos_[a][x] ];
    if(s==x) return 0;
    if(cand[b][pos_[a][s]]!=x) return 0;
  }
  return 1;
}
static int adj[2000][2000/8+2];
static inline int ADJ(int i,int j){return (adj[i][j>>3]>>(j&7))&1;}
static void setadj(int i,int j){adj[i][j>>3]|=1<<(j&7); adj[j][i>>3]|=1<<(i&7);}
int best=0, bestset[24];
int cur[24];
void dfs(int start,int depth,int target){
  if(depth==target){ if(depth>best){best=depth; memcpy(bestset,cur,depth*sizeof(int)); printf("clique %d\n",depth); fflush(stdout);} return;}
  for(int v=start;v<ncand;v++){
    int ok=1;
    for(int k=0;k<depth;k++) if(!ADJ(cur[k],v)){ok=0;break;}
    if(!ok) continue;
    cur[depth]=v;
    dfs(v+1,depth+1,target);
    if(best>=target) return;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  for(int i=0;i<n;i++) perm[i]=-1;
  gen(0);
  fprintf(stderr,"ncand=%d\n",ncand);
  for(int i=0;i<ncand;i++) for(int x=0;x<n;x++) pos_[i][cand[i][x]]=x;
  long edges=0;
  for(int i=0;i<ncand;i++) for(int j=i+1;j<ncand;j++) if(compat(i,j)){ setadj(i,j); edges++;}
  fprintf(stderr,"edges=%ld density=%.4f\n",edges, 2.0*edges/((double)ncand*(ncand-1)));
  int target=n-1;
  dfs(0,0,target);
  printf("best clique = %d (need %d)\n",best,target);
  for(int k=0;k<best;k++){ printf("perm:"); for(int x=0;x<n;x++) printf(" %d",cand[bestset[k]][x]); printf("\n");}
  return 0;
}

#include <stdio.h>
#include <string.h>
#include <stdint.h>
#define N 77
static int adj[N][N];
static int cn[N][N];
// full check: returns 1 if valid
static int check(void){
  memset(cn,-1,sizeof(cn));
  for(int w=0;w<N;w++) for(int a=0;a<N;a++) if(adj[w][a]) for(int b=a+1;b<N;b++) if(adj[w][b]){
    if(cn[a][b]!=-1) return 0;
    cn[a][b]=w; cn[b][a]=w;
  }
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) if(adj[a][b]){
    for(int w=0;w<N;w++){
      if(w==a||w==b) continue;
      int x=cn[a][w]; if(x==-1||x==b) continue;
      int y=cn[b][w]; if(y==-1||y==a||y==x) continue;
      return 0;
    }
  }
  return 1;
}
int main(int argc,char**argv){
  int bestcnt=0;
  int cand[64]; int nc=0;
  for(int i=1;i<=38;i++) cand[nc++]=i;
  for(int i1=0;i1<nc;i1++)for(int i2=i1+1;i2<nc;i2++)for(int i3=i2+1;i3<nc;i3++)for(int i4=i3+1;i4<nc;i4++){
    int S[8]={cand[i1],-cand[i1],cand[i2],-cand[i2],cand[i3],-cand[i3],cand[i4],-cand[i4]};
    for(int i=0;i<8;i++) S[i]=(S[i]%N+N)%N;
    // B2 check
    int seen[200]; memset(seen,0,sizeof(seen));
    int ok=1;
    for(int i=0;i<8&&ok;i++)for(int j=i;j<8&&ok;j++){ int s=(S[i]+S[j])%N; if(seen[s]){ok=0;} seen[s]=1; }
    if(!ok) continue;
    memset(adj,0,sizeof(adj));
    for(int i=0;i<N;i++)for(int j=0;j<8;j++){ int k=(i+S[j])%N; adj[i][k]=adj[k][i]=1; }
    if(check()){
      int ne=0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++) ne+=adj[i][j];
      printf("VALID %d %d %d %d  edges=%d\n",cand[i1],cand[i2],cand[i3],cand[i4],ne);
      FILE*f=fopen("/work/cay_valid.txt","a"); fprintf(f,"%d %d %d %d\n",cand[i1],cand[i2],cand[i3],cand[i4]); fclose(f);
      bestcnt++;
      if(bestcnt>20) return 0;
    }
  }
  printf("done found=%d\n",bestcnt);
  return 0;
}

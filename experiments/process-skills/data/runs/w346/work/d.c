#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 504
int nb[N][6];
int pos[N], cnt[N], p[N], bp[N];
int bestlen=0, fcnt=0;
long nodes=0, budget=0;
double tlim;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
void build_graph(){
  int dims[3]={7,8,9};
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=(x*8+y)*9+z; int k=0; int c[3]={x,y,z};
    for(int d=0;d<3;d++)for(int s=-1;s<=1;s+=2){
      int w[3]={c[0],c[1],c[2]}; w[d]=(w[d]+s+dims[d])%dims[d];
      nb[v][k++]=(w[0]*8+w[1])*9+w[2];
    }
  }
}
void save(){
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){int v=bp[i]; fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
  fclose(f);
}
void inc(int u,int L){
  pos[u]=L;
  for(int j=0;j<6;j++){int w=nb[u][j]; if(pos[w]==-1){ if(cnt[w]==0)fcnt--; cnt[w]++; }}
}
void dec(int u){
  for(int j=0;j<6;j++){int w=nb[u][j]; if(pos[w]==-1){ cnt[w]--; if(cnt[w]==0)fcnt++; }}
  pos[u]=-1;
}
void dfs(int L){
  if(L>bestlen){bestlen=L; memcpy(bp,p,sizeof(int)*L); save();}
  if(++nodes>=budget) return;
  if(L+fcnt+1<=bestlen) return;
  int c=p[L-1]; int cand[6],deg[6],nc=0;
  for(int j=0;j<6;j++){int u=nb[c][j]; if(pos[u]==-1&&cnt[u]==1) cand[nc++]=u;}
  if(!nc) return;
  for(int t=0;t<nc;t++){int u=cand[t],d=0;
    for(int j=0;j<6;j++){int w=nb[u][j]; if(pos[w]==-1&&cnt[w]==0)d++;}
    deg[t]=d;
  }
  // random shuffle then insertion sort by deg asc
  for(int t=nc-1;t>0;t--){int r=rand()%(t+1); int tmp=cand[t];cand[t]=cand[r];cand[r]=tmp; tmp=deg[t];deg[t]=deg[r];deg[r]=tmp;}
  for(int t=1;t<nc;t++){int cd=cand[t],dd=deg[t],k=t-1; while(k>=0&&deg[k]>dd){cand[k+1]=cand[k];deg[k+1]=deg[k];k--;} cand[k+1]=cd;deg[k+1]=dd;}
  for(int t=0;t<nc;t++){int u=cand[t]; p[L]=u; inc(u,L); dfs(L+1); dec(u); if(nodes>=budget) return;}
}
int main(int argc,char**argv){
  double sec = argc>1?atof(argv[1]):10.0;
  budget = argc>2?atol(argv[2]):200000;
  srand(argc>3?atoi(argv[3]):1);
  build_graph();
  tlim=now()+sec;
  long restarts=0;
  while(now()<tlim){
    restarts++;
    nodes=0;
    int L;
    if(bestlen>10 && (rand()%3)){ // start from random prefix of best
      int k=rand()% (bestlen<60?bestlen:60);
      L=bestlen-k; if(L<1)L=1;
      memcpy(p,bp,sizeof(int)*L);
    } else { p[0]=rand()%N; L=1; }
    memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt));
    fcnt=0;
    for(int i=0;i<L;i++){ pos[p[i]]=i; }
    // recompute cnt
    for(int i=0;i<L;i++)for(int j=0;j<6;j++){int w=nb[p[i]][j]; if(pos[w]==-1) cnt[w]++;}
    fcnt=0; for(int v=0;v<N;v++) if(pos[v]==-1&&cnt[v]==0) fcnt++;
    dfs(L);
  }
  printf("best %d restarts %ld\n",bestlen,restarts);
  save();
  return 0;
}

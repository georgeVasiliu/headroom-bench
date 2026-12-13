#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
int idx(int x,int y,int z){return x*NY*NZ+y*NZ+z;}
int nb[N][6];
int inpath[N], blocked[N], path[N];
int best=0, bestpath[N];
long long nodes=0, budget=0;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int freecnt;
void push(int w){
  inpath[w]=1;
  for(int k=0;k<6;k++){int u=nb[w][k]; if(!inpath[u]&&blocked[u]==0) freecnt--; blocked[u]++;}
}
void pop(int w){
  inpath[w]=0;
  for(int k=0;k<6;k++){int u=nb[w][k]; blocked[u]--; if(!inpath[u]&&blocked[u]==0) freecnt++;}
}
void savebest(int len){
  best=len; memcpy(bestpath,path,sizeof(int)*len);
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<len;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/(NY*NZ),(v/NZ)%NY,v%NZ);}
  fclose(f);
  printf("best %d (nodes %lld)\n",best,nodes); fflush(stdout);
}
void dfs(int len,int v){
  if(len>best) savebest(len);
  if(nodes++>budget) return;
  if(len+freecnt<=best) return;
  int cand[6],nc=0;
  for(int k=0;k<6;k++){int w=nb[v][k]; if(!inpath[w]&&blocked[w]==1) cand[nc++]=w;}
  for(int i=nc-1;i>0;i--){int j=(int)(rnd()%(i+1)); int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int t=0;t<nc;t++){
    int w=cand[t];
    push(w); path[len]=w;
    dfs(len+1,w);
    pop(w);
    if(nodes>budget) return;
  }
}
int main(int argc,char**argv){
  budget = argc>1?atoll(argv[1]):1000000LL;
  int restarts = argc>2?atoi(argv[2]):1000;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z); nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z); nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ); nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
  for(int r=0;r<restarts;r++){
    memset(inpath,0,sizeof(inpath)); memset(blocked,0,sizeof(blocked));
    freecnt=N; nodes=0;
    int s=(int)(rnd()%N);
    path[0]=s; push(s);
    dfs(1,s);
    if(nodes>budget) break;
  }
  printf("FINAL %d\n",best);
  return 0;
}

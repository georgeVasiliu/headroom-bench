#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define N (NX*NY)
#define MAXL 100
int adj[N][4];
int pos[N], path[MAXL], best[MAXL], bestlen=0, curlen=0;
int nbp[N];
long long nodes=0, nodelimit=0;
unsigned int rngstate=12345;
static inline unsigned int rnd(){ rngstate ^= rngstate<<13; rngstate ^= rngstate>>17; rngstate ^= rngstate<<5; return rngstate; }
static inline int vid(int x,int y){return x*NY+y;}
void build(void){int d[2]={NX,NY};
 for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){int v=vid(x,y),c=0,p[2]={x,y};
  for(int k=0;k<2;k++)for(int s=-1;s<=1;s+=2){int q[2]={p[0],p[1]};q[k]=(q[k]+s+d[k])%d[k];adj[v][c++]=vid(q[0],q[1]);}}}
void savebest(const char*fn){FILE*f=fopen(fn,"w");
 for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d\n",v/NY,v%NY);}fclose(f);}
void addv(int w){pos[w]=curlen;path[curlen++]=w;for(int i=0;i<4;i++){int u=adj[w][i];if(pos[u]<0)nbp[u]++;}}
void remv(int w){curlen--;pos[w]=-1;for(int i=0;i<4;i++){int u=adj[w][i];if(pos[u]<0)nbp[u]--;}}
int dfs(int v,int limit){
 if(curlen>bestlen){bestlen=curlen;memcpy(best,path,sizeof(int)*curlen);}
 if(curlen==limit)return 1;
 if(++nodes>nodelimit)return 2;
 int cand[4],key[4],nc=0;
 for(int i=0;i<4;i++){int w=adj[v][i];if(pos[w]<0&&nbp[w]==1){int s=0;for(int j=0;j<4;j++){int u=adj[w][j];if(pos[u]<0&&nbp[u]==1)s++;}cand[nc]=w;key[nc]=s;nc++;}}
 for(int i=1;i<nc;i++){int c=cand[i],k=key[i],j=i-1;while(j>=0&&(key[j]>k||(key[j]==k&&(rnd()&1)))){cand[j+1]=cand[j];key[j+1]=key[j];j--;}cand[j+1]=c;key[j+1]=k;}
 for(int i=0;i<nc;i++){addv(cand[i]);int r=dfs(cand[i],limit);remv(cand[i]);if(r)return r;}
 return 0;}
int main(int argc,char**argv){build();
 nodelimit=atoll(argv[1]);rngstate=(unsigned)atoi(argv[2])*2654435761u+1;int limit=atoi(argv[3]);
 for(int i=0;i<N;i++){pos[i]=-1;nbp[i]=0;}
 int st=rnd()%N;pos[st]=0;path[0]=st;curlen=1;for(int i=0;i<4;i++)nbp[adj[st][i]]++;
 nodes=0;dfs(st,limit);savebest("b2d.txt");printf("2D best %d nodes %lld\n",bestlen,nodes);return 0;}

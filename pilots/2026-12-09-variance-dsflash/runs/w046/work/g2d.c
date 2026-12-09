#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define N (NX*NY)
#define MAXL 100
int adj[N][4];
int pos[N],path[MAXL],best[MAXL],bestlen=0,curlen=0,nbp[N];
unsigned int rngstate=12345;
static inline unsigned int rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>17;rngstate^=rngstate<<5;return rngstate;}
static inline int vid(int x,int y){return x*NY+y;}
void build(void){int d[2]={NX,NY};
 for(int x=0;x<NX;x++)for(int y=0;y<NY;y++){int v=vid(x,y),c=0,p[2]={x,y};
  for(int k=0;k<2;k++)for(int s=-1;s<=1;s+=2){int q[2]={p[0],p[1]};q[k]=(q[k]+s+d[k])%d[k];adj[v][c++]=vid(q[0],q[1]);}}}
void savebest(const char*fn){FILE*f=fopen(fn,"w");for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d\n",v/NY,v%NY);}fclose(f);}
void addv(int w){pos[w]=curlen;path[curlen++]=w;for(int i=0;i<4;i++){int u=adj[w][i];if(pos[u]<0)nbp[u]++;}}
int main(int argc,char**argv){build();
 long long iters=atoll(argv[1]);rngstate=(unsigned)atoi(argv[2])*2654435761u+1;
 for(long long it=0;it<iters;it++){
  for(int i=0;i<N;i++){pos[i]=-1;nbp[i]=0;}
  int st=rnd()%N;pos[st]=0;path[0]=st;curlen=1;for(int i=0;i<4;i++)nbp[adj[st][i]]++;
  int v=st;
  for(;;){int cand[4],key[4],nc=0;
   for(int i=0;i<4;i++){int w=adj[v][i];if(pos[w]<0&&nbp[w]==1){int s=0;for(int j=0;j<4;j++){int u=adj[w][j];if(pos[u]<0&&nbp[u]==1)s++;}cand[nc]=w;key[nc]=s;nc++;}}
   if(!nc)break;
   int bi=0;for(int i=1;i<nc;i++)if(key[i]<key[bi])bi=i;
   int cnt=0,ch[4];for(int i=0;i<nc;i++)if(key[i]==key[bi])ch[cnt++]=i;
   v=cand[ch[rnd()%cnt]];addv(v);}
  if(curlen>bestlen){bestlen=curlen;memcpy(best,path,sizeof(int)*curlen);}
 }
 savebest("b2dg.txt");printf("2D greedy best %d\n",bestlen);return 0;}

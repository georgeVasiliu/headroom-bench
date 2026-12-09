#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXL 600
int adj[N][6];           /* order: x-,x+,y-,y+,z-,z+ */
int pos[N],path[MAXL],best[MAXL],bestlen=0,curlen=0,nbp[N];
long long nodes=0,nodelimit=0;
unsigned int rngstate=12345;
static inline unsigned int rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>17;rngstate^=rngstate<<5;return rngstate;}
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
void build(void){int d[3]={NX,NY,NZ};
 for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){int v=vid(x,y,z),c=0,p[3]={x,y,z};
  for(int k=0;k<3;k++)for(int s=-1;s<=1;s+=2){int q[3]={p[0],p[1],p[2]};q[k]=(q[k]+s+d[k])%d[k];adj[v][c++]=vid(q[0],q[1],q[2]);}}}
void savebest(const char*fn){FILE*f=fopen(fn,"w");
 for(int i=0;i<bestlen;i++){int v=best[i];int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
void addv(int w){pos[w]=curlen;path[curlen++]=w;for(int i=0;i<6;i++){int u=adj[w][i];if(pos[u]<0)nbp[u]++;}}
void remv(int w){curlen--;pos[w]=-1;for(int i=0;i<6;i++){int u=adj[w][i];if(pos[u]<0)nbp[u]--;}}
int mintgt[9],maxtgt[9];
int dfs(int v,int z,int cnt){
 if(curlen>bestlen){bestlen=curlen;memcpy(best,path,sizeof(int)*curlen);}
 if(++nodes>nodelimit)return 2;
 /* try 2D moves if allowed */
 if(cnt<maxtgt[z]){
  int cand[4],key[4],nc=0;
  for(int i=0;i<4;i++){int w=adj[v][i];if(pos[w]<0&&nbp[w]==1){
     int s=0;for(int j=0;j<4;j++){int u=adj[w][j];if(pos[u]<0&&nbp[u]==1)s++;}
     /* also count z+1 neighbour cleanliness */
     cand[nc]=w;key[nc]=s;nc++;}}
  for(int i=1;i<nc;i++){int c=cand[i],k=key[i],j=i-1;while(j>=0&&(key[j]>k||(key[j]==k&&(rnd()&1)))){cand[j+1]=cand[j];key[j+1]=key[j];j--;}cand[j+1]=c;key[j+1]=k;}
  for(int i=0;i<nc;i++){addv(cand[i]);int r=dfs(cand[i],z,cnt+1);remv(cand[i]);if(r==2)return 2;}
 }
 if(z<8&&cnt>=mintgt[z]){
  int w=adj[v][5]; /* z+ neighbour */
  if(pos[w]<0&&nbp[w]==1){addv(w);int r=dfs(w,z+1,1);remv(w);if(r==2)return 2;}
 }
 return 0;}
int main(int argc,char**argv){
 build();
 double tlimit=atof(argv[1]);nodelimit=atoll(argv[2]);
 rngstate=(unsigned)atoi(argv[3])*2654435761u+3;
 const char*out=argv[4];
 for(int i=0;i<9;i++){maxtgt[i]=atoi(argv[5+i]);mintgt[i]=maxtgt[i]-3;} maxtgt[8]=atoi(argv[14]);mintgt[8]=atoi(argv[15]);
 clock_t t0=clock();long long it=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  it++;
  for(int i=0;i<N;i++){pos[i]=-1;nbp[i]=0;}
  curlen=0;
  /* random start cell in layer 0 */
  int x=rnd()%NX,y=rnd()%NY;int st=vid(x,y,0);
  addv(st);nodes=0;dfs(st,0,1);
 }
 savebest(out);
 printf("layered best %d iters %lld\n",bestlen,it);
 return 0;}

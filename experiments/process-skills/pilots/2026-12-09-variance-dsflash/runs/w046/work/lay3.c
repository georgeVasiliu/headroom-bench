#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
#define MAXL 600
int adj[N][6];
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
int mint[9],maxt[9],cnt[9];
int dfs(int v,int z){
 if(curlen>bestlen){bestlen=curlen;memcpy(best,path,sizeof(int)*curlen);}
 if(++nodes>nodelimit)return 2;
 if(cnt[z]<maxt[z]){
  int cand[4],key[4],nc=0;
  for(int i=0;i<4;i++){int w=adj[v][i];if(pos[w]<0&&nbp[w]==1){
    int s=0;for(int j=0;j<4;j++){int u=adj[w][j];if(pos[u]<0&&nbp[u]==1)s++;}cand[nc]=w;key[nc]=s;nc++;}}
  for(int i=1;i<nc;i++){int c=cand[i],k=key[i],j=i-1;while(j>=0&&(key[j]>k||(key[j]==k&&(rnd()&1)))){cand[j+1]=cand[j];key[j+1]=key[j];j--;}cand[j+1]=c;key[j+1]=k;}
  for(int i=0;i<nc;i++){addv(cand[i]);cnt[z]++;int r=dfs(cand[i],z);cnt[z]--;remv(cand[i]);if(r==2)return 2;}
 }
 if(cnt[z]>=mint[z]){
  for(int d=4;d<6;d++){int w=adj[v][d];if(pos[w]<0&&nbp[w]==1){
     int nz=(d==4)?(z+NZ-1)%NZ:(z+1)%NZ;
     addv(w);cnt[nz]++;int r=dfs(w,nz);cnt[nz]--;remv(w);if(r==2)return 2;}}
 }
 return 0;}
int main(int argc,char**argv){
 build();
 double tlimit=atof(argv[1]);nodelimit=atoll(argv[2]);
 rngstate=(unsigned)atoi(argv[3])*2654435761u+3;
 const char*out=argv[4];
 int mi=atoi(argv[5]),ma=atoi(argv[6]);
 for(int i=0;i<9;i++){mint[i]=mi;maxt[i]=ma;}
 clock_t t0=clock();long long it=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  it++;
  for(int i=0;i<N;i++){pos[i]=-1;nbp[i]=0;}
  for(int i=0;i<9;i++)cnt[i]=0;
  curlen=0;
  int x=rnd()%NX,y=rnd()%NY,z=rnd()%NZ;int st=vid(x,y,z);
  addv(st);cnt[z]=1;nodes=0;dfs(st,z);
 }
 savebest(out);
 printf("lay3 best %d iters %lld (min %d max %d)\n",bestlen,it,mi,ma);
 return 0;}

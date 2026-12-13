#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)
int adj[N][6];
static inline int idx(int x,int y,int z){return (x*Y+y)*Z+z;}
unsigned char inpath[N];int adjcnt[N];
int path[2*N+10];int best[N],bestlen=0;
int head,tail;
double t0;double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0)+1e-9*t.tv_nsec;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
void build(){for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){int v=idx(x,y,z),k=0;int dim[3]={X,Y,Z};int c[3]={x,y,z};for(int d=0;d<3;d++){int w[3]={c[0],c[1],c[2]};w[d]=(w[d]+1)%dim[d];adj[v][k++]=idx(w[0],w[1],w[2]);w[0]=c[0];w[1]=c[1];w[2]=c[2];w[d]=(w[d]-1+dim[d])%dim[d];adj[v][k++]=idx(w[0],w[1],w[2]);}}}
void addv(int v){inpath[v]=1;for(int k=0;k<6;k++)adjcnt[adj[v][k]]++;}
void remv(int v){inpath[v]=0;for(int k=0;k<6;k++)adjcnt[adj[v][k]]--;}
int onward(int w){int c=0;for(int k=0;k<6;k++){int u=adj[w][k];if(!inpath[u]&&adjcnt[u]==0)c++;}return c;}
void savebest(int len){bestlen=len;int p=head;for(int i=0;i<len;i++)best[i]=path[p++];FILE*f=fopen("/work/best.txt","w");for(int i=0;i<len;i++){int v=best[i];int z=v%Z;int y=(v/Z)%Y;int x=v/(Z*Y);fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
long nodes,limit;int aborted;double timelimit;
void dfs(int len){
 if(++nodes>limit){aborted=1;return;}
 if((nodes&2047)==0&&now()>timelimit){aborted=1;return;}
 if(len>bestlen)savebest(len);
 if(aborted)return;
 int cand[12],con[12],side[12],cn=0;
 int e=path[head];for(int k=0;k<6;k++){int w=adj[e][k];if(!inpath[w]&&adjcnt[w]==1){cand[cn]=w;con[cn]=onward(w);side[cn]=0;cn++;}}
 if(len>1){e=path[tail];for(int k=0;k<6;k++){int w=adj[e][k];if(!inpath[w]&&adjcnt[w]==1){cand[cn]=w;con[cn]=onward(w);side[cn]=1;cn++;}}}
 if(cn==0)return;
 for(int i=1;i<cn;i++){int c=cand[i],o=con[i],s=side[i];int j=i-1;while(j>=0&&con[j]>o){cand[j+1]=cand[j];con[j+1]=con[j];side[j+1]=side[j];j--;}cand[j+1]=c;con[j+1]=o;side[j+1]=s;}
 int i=0;while(i<cn){int j=i;while(j+1<cn&&con[j+1]==con[i])j++;for(int a=j;a>i;a--){int b=i+rnd()%(a-i+1);int t=cand[a];cand[a]=cand[b];cand[b]=t;t=side[a];side[a]=side[b];side[b]=t;}i=j+1;}
 for(int q=0;q<cn;q++){int w=cand[q];if(side[q]==0){path[--head]=w;addv(w);dfs(len+1);remv(w);head++;}else{path[++tail]=w;addv(w);dfs(len+1);remv(w);tail--;}if(aborted)return;}
}
int main(int argc,char**argv){
 build();timelimit=argc>1?atof(argv[1]):20.0;rngstate=(argc>2?strtoull(argv[2],0,10):1)*2654435761ULL+1;
 struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);t0=tt.tv_sec+1e-9*tt.tv_nsec;
 // initial best: random greedy quick or read file? We'll do random greedy restarts for 5% time then ILS.
 // do a short random DFS phase
 int phase1=(int)(timelimit*0.1)+1;
 while(now()<phase1){memset(inpath,0,N);memset(adjcnt,0,sizeof(adjcnt));head=N;tail=N;int s=rnd()%N;path[N]=s;addv(s);nodes=0;limit=300000;aborted=0;dfs(1);}
 int iters=0;
 while(now()<timelimit){
   iters++;
   // choose prefix length
   int lo=bestlen-70;if(lo<1)lo=1;
   int L=lo+rnd()%(bestlen-lo);
   // direction
   int rev=rnd()&1;
   memset(inpath,0,N);memset(adjcnt,0,sizeof(adjcnt));
   head=N;tail=N+L-1;
   for(int i=0;i<L;i++){int v=rev?best[bestlen-1-i]:best[i];path[N+i]=v;addv(v);}
   nodes=0;limit=argc>3?atol(argv[3]):300000;aborted=0;
   dfs(L);
 }
 printf("bestlen=%d iters=%d time=%.2f\n",bestlen,iters,now());
 return 0;
}

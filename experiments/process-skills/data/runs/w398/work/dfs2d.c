#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define X 7
#define Y 8
#define N (X*Y)
int adj[N][4];
static inline int idx(int x,int y){return x*Y+y;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
void build(){for(int x=0;x<X;x++)for(int y=0;y<Y;y++){int v=idx(x,y),k=0;adj[v][k++]=idx((x+1)%X,y);adj[v][k++]=idx((x+X-1)%X,y);adj[v][k++]=idx(x,(y+1)%Y);adj[v][k++]=idx(x,(y+Y-1)%Y);}}
unsigned char in[N];int ad[N];int path[2*N+10];int best[N],bestlen=0,head,tail;
double t0;double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0)+1e-9*t.tv_nsec;}
void savebest(int len){bestlen=len;int p=head;for(int i=0;i<len;i++)best[i]=path[p++];FILE*f=fopen("/work/best2d.txt","w");for(int i=0;i<len;i++){int v=best[i];fprintf(f,"%d %d\n",v/Y,v%Y);}fclose(f);}
void addv(int v){in[v]=1;for(int k=0;k<4;k++)ad[adj[v][k]]++;}
void remv(int v){in[v]=0;for(int k=0;k<4;k++)ad[adj[v][k]]--;}
int onward(int w){int c=0;for(int k=0;k<4;k++){int u=adj[w][k];if(!in[u]&&ad[u]==0)c++;}return c;}
long nodes,limit;int aborted;double tl;
void dfs(int len){if(++nodes>limit){aborted=1;return;}if((nodes&1023)==0&&now()>tl){aborted=1;return;}if(len>bestlen)savebest(len);if(aborted)return;
 int cand[8],con[8],side[8],cn=0;
 int e=path[head];for(int k=0;k<4;k++){int w=adj[e][k];if(!in[w]&&ad[w]==1){cand[cn]=w;con[cn]=onward(w);side[cn]=0;cn++;}}
 if(len>1){e=path[tail];for(int k=0;k<4;k++){int w=adj[e][k];if(!in[w]&&ad[w]==1){cand[cn]=w;con[cn]=onward(w);side[cn]=1;cn++;}}}
 if(cn==0)return;
 for(int i=1;i<cn;i++){int c=cand[i],o=con[i],s=side[i];int j=i-1;while(j>=0&&con[j]>o){cand[j+1]=cand[j];con[j+1]=con[j];side[j+1]=side[j];j--;}cand[j+1]=c;con[j+1]=o;side[j+1]=s;}
 int i=0;while(i<cn){int j=i;while(j+1<cn&&con[j+1]==con[i])j++;for(int a=j;a>i;a--){int b=i+rnd()%(a-i+1);int t=cand[a];cand[a]=cand[b];cand[b]=t;t=side[a];side[a]=side[b];side[b]=t;}i=j+1;}
 for(int q=0;q<cn;q++){int w=cand[q];if(side[q]==0){path[--head]=w;addv(w);dfs(len+1);remv(w);head++;}else{path[++tail]=w;addv(w);dfs(len+1);remv(w);tail--;}if(aborted)return;}
}
int main(int argc,char**argv){build();tl=argc>1?atof(argv[1]):5.0;rngstate=(argc>2?strtoull(argv[2],0,10):1)*2654435761ULL+1;struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);t0=tt.tv_sec+1e-9*tt.tv_nsec;
 int rest=0;while(now()<tl){memset(in,0,N);memset(ad,0,sizeof(ad));head=N;tail=N;int s=rnd()%N;path[N]=s;addv(s);nodes=0;limit=5000000;aborted=0;dfs(1);rest++;if(bestlen>=40)break;}
 printf("best2d=%d rest=%d time=%.2f\n",bestlen,rest,now());return 0;}

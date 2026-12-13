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
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
void build(){for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){int v=idx(x,y,z),k=0;int dim[3]={X,Y,Z};int c[3]={x,y,z};for(int d=0;d<3;d++){int w[3]={c[0],c[1],c[2]};w[d]=(w[d]+1)%dim[d];adj[v][k++]=idx(w[0],w[1],w[2]);w[0]=c[0];w[1]=c[1];w[2]=c[2];w[d]=(w[d]-1+dim[d])%dim[d];adj[v][k++]=idx(w[0],w[1],w[2]);}}}
double t0;
double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return (t.tv_sec-t0)+1e-9*t.tv_nsec;}
typedef struct { unsigned char in[N]; unsigned char ad[N]; short path[N]; short len; } State;
int bestlen=0; short bestpath[N];
void savebest(State*s){bestlen=s->len;memcpy(bestpath,s->path,s->len*sizeof(short));FILE*f=fopen("/work/best.txt","w");for(int i=0;i<s->len;i++){int v=s->path[i];int z=v%Z;int y=(v/Z)%Y;int x=v/(Z*Y);fprintf(f,"%d %d %d\n",x,y,z);}fclose(f);}
static inline int onward(unsigned char*in,unsigned char*ad,int w){int c=0;for(int k=0;k<6;k++){int u=adj[w][k];if(!in[u]&&ad[u]==0)c++;}return c;}
unsigned char rin[N],rad[N];
int rollout(unsigned char*in,unsigned char*ad,int head,int tail,int len){
  memcpy(rin,in,N);memcpy(rad,ad,N);
  int h=head,t=tail,l=len;
  while(1){
    int beston=99,cnt=0,cand=-1,side=0;
    for(int k=0;k<6;k++){int w=adj[h][k];if(!rin[w]&&rad[w]==1){int o=onward(rin,rad,w);if(o<beston){beston=o;cnt=1;cand=w;side=0;}else if(o==beston){cnt++;if(rnd()%(unsigned)cnt==0){cand=w;side=0;}}}}
    if(l>1){for(int k=0;k<6;k++){int w=adj[t][k];if(!rin[w]&&rad[w]==1){int o=onward(rin,rad,w);if(o<beston){beston=o;cnt=1;cand=w;side=1;}else if(o==beston){cnt++;if(rnd()%(unsigned)cnt==0){cand=w;side=1;}}}}}
    if(cand<0)break;
    rin[cand]=1;for(int k=0;k<6;k++)rad[adj[cand][k]]++;
    if(l==1){t=cand;} else if(side==0)h=cand; else t=cand;
    l++;
  }
  return l;
}
static inline void addtail(State*s,int v){s->in[v]=1;for(int k=0;k<6;k++)s->ad[adj[v][k]]++;s->path[s->len++]=v;}
static inline void addhead(State*s,int v){s->in[v]=1;for(int k=0;k<6;k++)s->ad[adj[v][k]]++;for(int i=s->len;i>0;i--)s->path[i]=s->path[i-1];s->path[0]=v;s->len++;}
int K;
State *states,*heap; int *hscore; int hsize;
// min-heap by score
void heap_up(int i){while(i>0){int p=(i-1)/2;if(hscore[p]<=hscore[i])break;State tmp=heap[p];heap[p]=heap[i];heap[i]=tmp;int ts=hscore[p];hscore[p]=hscore[i];hscore[i]=ts;i=p;}}
void heap_down(int i){while(1){int l=2*i+1,r=l+1,m=i;if(l<hsize&&hscore[l]<hscore[m])m=l;if(r<hsize&&hscore[r]<hscore[m])m=r;if(m==i)break;State tmp=heap[m];heap[m]=heap[i];heap[i]=tmp;int ts=hscore[m];hscore[m]=hscore[i];hscore[i]=ts;i=m;}}
void heap_push(State*s,int sc){if(hsize<K){heap[hsize]=*s;hscore[hsize]=sc;hsize++;heap_up(hsize-1);}else if(sc>hscore[0]){heap[0]=*s;hscore[0]=sc;heap_down(0);}}
int main(int argc,char**argv){
  build();
  double timelimit=argc>1?atof(argv[1]):20.0;
  K=argc>2?atoi(argv[2]):300;
  unsigned long long seed=argc>3?strtoull(argv[3],0,10):1;
  rngstate=seed*2654435761ULL+1;
  clock_gettime(CLOCK_MONOTONIC,&(struct timespec){0});
  {struct timespec tt;clock_gettime(CLOCK_MONOTONIC,&tt);t0=tt.tv_sec+1e-9*tt.tv_nsec;}
  states=malloc(sizeof(State)*K);heap=malloc(sizeof(State)*K);hscore=malloc(sizeof(int)*K);
  // init: states = single vertices, but we want diverse. use K random starts
  for(int i=0;i<K;i++){State*s=&states[i];memset(s->in,0,N);memset(s->ad,0,N);int v=rnd()%N;s->path[0]=v;s->len=1;s->in[v]=1;for(int k=0;k<6;k++)s->ad[adj[v][k]]++;if(s->len>bestlen)savebest(s);}
  int nstates=K;
  int depth=1;
  while(nstates>0 && now()<timelimit){
    hsize=0;
    for(int si=0;si<nstates;si++){
      State*p=&states[si];
      int h=p->path[0],t=p->path[p->len-1];
      // candidates: (w,side)
      int cand[12],side[12],cn=0;
      for(int k=0;k<6;k++){int w=adj[h][k];if(!p->in[w]&&p->ad[w]==1){cand[cn]=w;side[cn]=0;cn++;}}
      if(p->len>1)for(int k=0;k<6;k++){int w=adj[t][k];if(!p->in[w]&&p->ad[w]==1){cand[cn]=w;side[cn]=1;cn++;}}
      for(int q=0;q<cn;q++){
        int w=cand[q];
        // score via rollout on temp
        int nh,nl;
        unsigned char tin[N],tad[N];
        memcpy(tin,p->in,N);memcpy(tad,p->ad,N);
        tin[w]=1;for(int k=0;k<6;k++)tad[adj[w][k]]++;
        int nhead=p->path[0],ntail=p->path[p->len-1];
        if(p->len==1){ntail=w;nh=nhead;nl=2;}
        else if(side[q]==0){nhead=w;nh=nhead;nl=p->len+1;}
        else {ntail=w;nh=nhead;nl=p->len+1;}
        int sc=rollout(tin,tad,nhead,ntail,nl);
        if(sc>bestlen){ // construct full child and save if it's a completed path? sc is rollout final len >= child len; only save child if child len > bestlen (not rollout)
        }
        if(p->len+1>bestlen){ State ch=*p; if(p->len==1){addtail(&ch,w);} else if(side[q]==0)addhead(&ch,w); else addtail(&ch,w); savebest(&ch);} 
        // push child into heap if promising
        if(hsize<K || sc>hscore[0]){
          State ch=*p;
          if(p->len==1)addtail(&ch,w); else if(side[q]==0)addhead(&ch,w); else addtail(&ch,w);
          heap_push(&ch,sc);
        }
        if(now()>timelimit)break;
      }
      if(now()>timelimit)break;
    }
    // move heap to states
    nstates=hsize;
    for(int i=0;i<nstates;i++)states[i]=heap[i];
    depth++;
  }
  printf("bestlen=%d depth=%d time=%.2f K=%d\n",bestlen,depth,now(),K);
  return 0;
}

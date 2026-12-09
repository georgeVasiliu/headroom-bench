#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <setjmp.h>
#define N 504
int X=7,Y=8,Z=9;
int adj[N][6];
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rn(int n){return (int)(rnd()%(unsigned long long)n);}
int inpath[N], adjcnt[N], free0;
int dq[N],hd,tl;
int gbest[N], glen=0;
int base[N], blen=0;
int runb[N], rlen=0;
static inline int plen(){return tl-hd+1;}
static inline void addv(int v){inpath[v]=1;if(adjcnt[v]==0)free0--;for(int i=0;i<6;i++){int u=adj[v][i];if(adjcnt[u]==0)free0--;adjcnt[u]++;}}
static inline void remv(int v){inpath[v]=0;if(adjcnt[v]==0)free0++;for(int i=0;i<6;i++){int u=adj[v][i];adjcnt[u]--;if(adjcnt[u]==0)free0++;}}
jmp_buf jb; long nodes,budget;
void dfs(){
  if(++nodes>budget) longjmp(jb,1);
  int L=plen();
  if(L>rlen){rlen=L;memcpy(runb,dq+hd,sizeof(int)*L);}
  if(L>glen){glen=L;memcpy(gbest,dq+hd,sizeof(int)*L);}
  if(L+free0+2<=glen)return;
  int ends[2]={dq[tl],dq[hd]};
  int order[2]={0,1}; if(rn(2)){order[0]=1;order[1]=0;}
  for(int oi=0;oi<2;oi++){
    int which=order[oi], e=ends[which];
    int cand[6],nc=0;
    for(int i=0;i<6;i++){int u=adj[e][i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
    for(int i=nc-1;i>0;i--){int j=rn(i+1),t=cand[i];cand[i]=cand[j];cand[j]=t;}
    for(int i=0;i<nc;i++){
      int u=cand[i];addv(u);
      if(which==0){dq[++tl]=u;dfs();tl--;}
      else {dq[--hd]=u;dfs();hd++;}
      remv(u);
    }
  }
}
void clearstate(){memset(inpath,0,sizeof inpath);memset(adjcnt,0,sizeof adjcnt);free0=N;hd=N/2;tl=N/2-1;}
void setprefix(const int*src,int k,int rev){
  clearstate();
  if(!rev){for(int i=0;i<k;i++){int v=src[i];dq[++tl]=v;addv(v);}}
  else {for(int i=k-1;i>=0;i--){int v=src[i];dq[++tl]=v;addv(v);}}
}
void saveres(){
  FILE*f=fopen("best.txt","w");for(int i=0;i<glen;i++){int v=gbest[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);}fclose(f);
}
int main(int argc,char**argv){
  long iters=atol(argv[1]); long b=atol(argv[2]); int trunc=atoi(argv[3]);
  rs = argc>4?strtoull(argv[4],0,10):88172645463325252ULL;
  int delta = argc>5?atoi(argv[5]):0;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z),d=0;
    for(int k=0;k<3;k++){int dd=(k==0?X:(k==1?Y:Z));for(int s=-1;s<=1;s+=2){int w[3]={x,y,z};w[k]=(w[k]+s+dd)%dd;adj[v][d++]=vid(w[0],w[1],w[2]);}}
  }
  for(int it=0;it<20000;it++){
    clearstate();
    int v=rn(N);dq[++tl]=v;addv(v);
    while(1){
      int e[2]={dq[tl],dq[hd]};int w=rn(2),p=-1,cand[12],nc=0;
      for(int i=0;i<6;i++){int u=adj[e[w]][i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
      if(nc){p=cand[rn(nc)];addv(p);if(w==0)dq[++tl]=p;else dq[--hd]=p;continue;}
      w=1-w;nc=0;
      for(int i=0;i<6;i++){int u=adj[e[w]][i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
      if(!nc)break;
      p=cand[rn(nc)];addv(p);if(w==0)dq[++tl]=p;else dq[--hd]=p;
    }
    if(plen()>glen){glen=plen();memcpy(gbest,dq+hd,sizeof(int)*glen);}
  }
  memcpy(base,gbest,sizeof(int)*glen);blen=glen;
  printf("after greedy %d\n",glen);
  int last=glen;
  for(long it=0;it<iters;it++){
    int k;
    if(blen<=1)k=0; else {int lo=blen-trunc; if(lo<1)lo=1; k=lo+rn(blen-lo);}
    setprefix(base,k,rn(2));
    rlen=0;
    nodes=0;budget=b;
    if(!setjmp(jb))dfs();
    if(rlen>=blen-delta && rlen>0){memcpy(base,runb,sizeof(int)*rlen);blen=rlen;}
    else if(rn(4)==0){memcpy(base,gbest,sizeof(int)*glen);blen=glen;}
    if(glen>last){last=glen;saveres();printf("it %ld glen %d\n",it,glen);}
  }
  saveres();
  printf("final %d\n",glen);
}

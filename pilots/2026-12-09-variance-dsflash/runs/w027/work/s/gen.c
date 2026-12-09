#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <setjmp.h>
int X=7,Y=8,Z=9,N;
int *adj; /* N*6 */
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rn(int n){return (int)(rnd()%(unsigned long long)n);}
int *inpath,*adjcnt,free0;
int *dq,hd,tl;
int *best, blen=0;
static inline int plen(){return tl-hd+1;}
static inline void addv(int v){inpath[v]=1;if(adjcnt[v]==0)free0--;for(int i=0;i<6;i++){int u=adj[v*6+i];if(adjcnt[u]==0)free0--;adjcnt[u]++;}}
static inline void remv(int v){inpath[v]=0;if(adjcnt[v]==0)free0++;for(int i=0;i<6;i++){int u=adj[v*6+i];adjcnt[u]--;if(adjcnt[u]==0)free0++;}}
jmp_buf jb; long nodes,budget;
static void savebest(){int L=plen();if(L>blen){blen=L;memcpy(best,dq+hd,sizeof(int)*L);}}
void dfs(){
  if(++nodes>budget) longjmp(jb,1);
  if(plen()>blen) savebest();
  if(plen()+free0+2<=blen)return;
  int ends[2]={dq[tl],dq[hd]};
  int order[2]={0,1}; if(rn(2)){order[0]=1;order[1]=0;}
  for(int oi=0;oi<2;oi++){
    int which=order[oi], e=ends[which];
    int cand[6],nc=0;
    for(int i=0;i<6;i++){int u=adj[e*6+i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
    for(int i=nc-1;i>0;i--){int j=rn(i+1),t=cand[i];cand[i]=cand[j];cand[j]=t;}
    for(int i=0;i<nc;i++){
      int u=cand[i];addv(u);
      if(which==0){dq[++tl]=u;dfs();tl--;}
      else {dq[--hd]=u;dfs();hd++;}
      remv(u);
    }
  }
}
void clearstate(){memset(inpath,0,sizeof(int)*N);memset(adjcnt,0,sizeof(int)*N);free0=N;hd=N;tl=N-1;}
void setprefix(int k,int rev){
  clearstate();
  if(!rev){for(int i=0;i<k;i++){int v=best[i];dq[++tl]=v;addv(v);}}
  else {for(int i=k-1;i>=0;i--){int v=best[i];dq[++tl]=v;addv(v);}}
}
void saveres(const char*fn){
  FILE*f=fopen(fn,"w");for(int i=0;i<blen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);}fclose(f);
}
int main(int argc,char**argv){
  X=atoi(argv[1]);Y=atoi(argv[2]);Z=atoi(argv[3]);
  long iters=atol(argv[4]); long b=atol(argv[5]); int trunc=atoi(argv[6]);
  rs = argc>7?strtoull(argv[7],0,10):88172645463325252ULL;
  N=X*Y*Z;
  adj=malloc(N*6*sizeof(int));inpath=malloc(N*sizeof(int));adjcnt=malloc(N*sizeof(int));
  dq=malloc(2*N*sizeof(int));best=malloc(N*sizeof(int));
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){
    int v=vid(x,y,z),d=0;
    for(int k=0;k<3;k++){int dd=(k==0?X:(k==1?Y:Z));for(int s=-1;s<=1;s+=2){int w[3]={x,y,z};w[k]=(w[k]+s+dd)%dd;adj[v*6+d++]=vid(w[0],w[1],w[2]);}}
  }
  for(int it=0;it<20000;it++){
    clearstate();
    int v=rn(N);dq[++tl]=v;addv(v);
    while(1){
      int e[2]={dq[tl],dq[hd]};int w=rn(2),p=-1,cand[12],nc=0;
      for(int i=0;i<6;i++){int u=adj[e[w]*6+i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
      if(nc){p=cand[rn(nc)];addv(p);if(w==0)dq[++tl]=p;else dq[--hd]=p;continue;}
      w=1-w;nc=0;
      for(int i=0;i<6;i++){int u=adj[e[w]*6+i];if(!inpath[u]&&adjcnt[u]==1)cand[nc++]=u;}
      if(!nc)break;
      p=cand[rn(nc)];addv(p);if(w==0)dq[++tl]=p;else dq[--hd]=p;
    }
    savebest();
  }
  printf("N=%d after greedy %d\n",N,blen);
  int last=blen;
  for(long it=0;it<iters;it++){
    int k;
    if(blen<=1)k=0; else {int lo=blen-trunc; if(lo<1)lo=1; k=lo+rn(blen-lo);}
    setprefix(k,rn(2));
    nodes=0;budget=b;
    if(!setjmp(jb))dfs();
    if(blen>last){last=blen;}
  }
  char fn[64];sprintf(fn,"best_%dx%dx%d.txt",X,Y,Z);saveres(fn);
  printf("N=%d final %d\n",N,blen);
}

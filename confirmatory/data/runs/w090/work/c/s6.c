#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int nbr[N][6];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static int used[N],cnt[N];
static int dq[2*N];
static int best=0,bestpath[N];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static long long nodes=0,budget=0;
static int stopped=0;
static int q[N],stamp=0,markstamp[N];
static int tag=0,randp=0,reachmode=1,prefixp=50;

static void addv(int u){used[u]=1;for(int i=0;i<6;i++)cnt[nbr[u][i]]++;}
static void remv(int u){used[u]=0;for(int i=0;i<6;i++)cnt[nbr[u][i]]--;}

static void savebest(){
  char tmp[80];sprintf(tmp,"/work/c/b6_%d_%d.txt",tag,best);
  FILE*f=fopen(tmp,"w");
  for(int i=0;i<best;i++){int v=bestpath[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);}
  fclose(f);
}

static int reach(int u){
  stamp++;
  int head=0,tail=0,tot=0,leaves=0;
  for(int i=0;i<6;i++){
    int w=nbr[u][i];
    if(!used[w]&&cnt[w]==1){markstamp[w]=stamp;q[tail++]=w;tot++;}
  }
  while(head<tail){
    int v=q[head++];
    int dg=0;
    for(int i=0;i<6;i++){
      int w=nbr[v][i];
      if(!used[w]&&cnt[w]==0){dg++;if(markstamp[w]!=stamp){markstamp[w]=stamp;q[tail++]=w;tot++;}}
    }
    if(dg<=1)leaves++;
  }
  int b=tot-(leaves>0?leaves-1:0);
  return b;
}

static void dfs(int lo,int hi){
  int m=hi-lo;
  if(m>best){best=m;memcpy(bestpath,dq+lo,sizeof(int)*m);savebest();}
  if(++nodes>budget){stopped=1;return;}
  int e=dq[hi-1];
  int cand[6],f[6],nc=0;
  for(int i=0;i<6;i++){int w=nbr[e][i];if(!used[w]&&cnt[w]==1)cand[nc++]=w;}
  if(nc==0)return;
  if(reachmode){ int r=reach(e); if(m+r<=best)return; }
  for(int i=0;i<nc;i++){
    int w=cand[i],c=0;
    for(int j=0;j<6;j++){int x=nbr[w][j];if(!used[x]&&cnt[x]==0)c++;}
    f[i]=c;
  }
  for(int i=0;i<nc;i++){
    int bi=i;
    for(int j=i+1;j<nc;j++){int better=(f[j]<f[bi]);if(f[j]==f[bi])better=(xr()&1);if(better)bi=j;}
    int t=cand[i];cand[i]=cand[bi];cand[bi]=t;t=f[i];f[i]=f[bi];f[bi]=t;
  }
  if(nc>1&&rnd(100)<randp){int k=1+rnd(nc-1);int t=cand[0];cand[0]=cand[k];cand[k]=t;}
  for(int i=0;i<nc;i++){
    int w=cand[i];
    dq[hi]=w;addv(w);dfs(lo,hi+1);remv(w);
    if(stopped)return;
  }
}

int main(int argc,char**argv){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z);nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z);nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ);nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  double tlimit=argc>1?atof(argv[1]):10.0;
  budget=argc>2?atoll(argv[2]):200000;
  randp=argc>3?atoi(argv[3]):0;
  reachmode=argc>4?atoi(argv[4]):1;
  prefixp=argc>5?atoi(argv[5]):50;
  tag=argc>6?atoi(argv[6]):0;
  if(argc>7)rngstate=(unsigned long long)atoll(argv[7])*2654435761ULL+12345;
  struct timespec t0,t1;clock_gettime(CLOCK_MONOTONIC,&t0);
  long long iters=0;
  while(1){
    clock_gettime(CLOCK_MONOTONIC,&t1);
    double el=(t1.tv_sec-t0.tv_sec)+1e-9*(t1.tv_nsec-t0.tv_nsec);
    if(el>tlimit)break;
    memset(used,0,sizeof used);memset(cnt,0,sizeof cnt);
    int d=1,rev=0;
    if(best>20&&rnd(100)<prefixp){
      int lo = best*3/4; if(lo<2)lo=2;
      d = lo + rnd(best-lo);
      if(d>best-1)d=best-1;
      rev = rnd(2);
    }
    if(d==1){
      int s=rnd(N);dq[N]=s;addv(s);
    } else {
      for(int i=0;i<d;i++){int v=rev?bestpath[best-1-i]:bestpath[i];dq[N+i]=v;addv(v);}
    }
    stopped=0;nodes=0;
    dfs(N,N+d);
    iters++;
  }
  printf("FINAL %d iters %lld (budget %lld randp %d reach %d prefixp %d tag %d)\n",best,iters,budget,randp,reachmode,prefixp,tag);
  return 0;
}

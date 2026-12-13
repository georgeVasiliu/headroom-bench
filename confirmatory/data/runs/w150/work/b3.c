#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)
static int nbr[N][6];
static int occ[N],cnt[N];
static int path[2*N]; static int lo,hi;
static int best[N],bestlen=0;
static long long nodes,budget;
static unsigned long long rs;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
static char outfile[128];
static void save(){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);}
  fclose(f);
}
static void dfs(){
  nodes++;
  int L=hi-lo;
  if(L>bestlen){bestlen=L;memcpy(best,path+lo,sizeof(int)*L);save();}
  if(nodes>budget)return;
  int f=path[lo],b=path[hi-1];
  int cf[6],nf=0,cb[6],nb=0;
  for(int i=0;i<6;i++){int u=nbr[f][i];if(!occ[u]&&cnt[u]==1)cf[nf++]=u;}
  for(int i=0;i<6;i++){int u=nbr[b][i];if(!occ[u]&&cnt[u]==1)cb[nb++]=u;}
  int front, nc; int *cand;
  if(nf==0&&nb==0)return;
  if(nf==0){front=0;nc=nb;cand=cb;}
  else if(nb==0){front=1;nc=nf;cand=cf;}
  else if(nf<nb){front=1;nc=nf;cand=cf;}
  else if(nb<nf){front=0;nc=nb;cand=cb;}
  else {front=rnd(2);nc=front?nf:nb;cand=front?cf:cb;}
  for(int i=nc-1;i>0;i--){int j=rnd(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
  for(int i=0;i<nc;i++){
    int u=cand[i];
    if(front)path[--lo]=u; else path[hi++]=u;
    occ[u]=1; for(int k=0;k<6;k++)cnt[nbr[u][k]]++;
    dfs();
    if(front)lo++; else hi--;
    occ[u]=0; for(int k=0;k<6;k++)cnt[nbr[u][k]]--;
    if(nodes>budget)return;
  }
}
int main(int argc,char**argv){
  double T=argc>1?atof(argv[1]):10; rs=argc>2?strtoull(argv[2],0,10):1; int B=argc>3?atoi(argv[3]):8000;
  strcpy(outfile,argc>4?argv[4]:"bb.txt");
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%X,y,z); nbr[v][k++]=vid((x+X-1)%X,y,z);
    nbr[v][k++]=vid(x,(y+1)%Y,z); nbr[v][k++]=vid(x,(y+Y-1)%Y,z);
    nbr[v][k++]=vid(x,y,(z+1)%Z); nbr[v][k++]=vid(x,y,(z+Z-1)%Z);}
  memset(occ,0,sizeof(occ));
  if(argc>5){FILE*g=fopen(argv[5],"r");int x,y,z;while(g&&fscanf(g,"%d %d %d",&x,&y,&z)==3)best[bestlen++]=vid(x,y,z);if(g)fclose(g);fprintf(stderr,"init %d\n",bestlen);}
  clock_t t0=clock(); long long it=0; int tmp[N];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<T){
    it++;
    int r=rnd(100);
    if(bestlen<5||r<6){
      int s=rnd(N); lo=hi=N; path[hi++]=s; occ[s]=1; for(int k=0;k<6;k++)cnt[nbr[s][k]]++;
      nodes=0; budget=B; dfs();
      for(int k=lo;k<hi;k++){int u=path[k];occ[u]=0;for(int j=0;j<6;j++)cnt[nbr[u][j]]--;}
    } else {
      int rev=rnd(2); int maxk=bestlen-1; if(maxk>80)maxk=80;
      int k = (r<20)?0:1+rnd(maxk);
      int keep=bestlen-k; if(keep<1)keep=1;
      for(int i=0;i<keep;i++)tmp[i]=rev?best[bestlen-1-i]:best[i];
      lo=hi=N;
      for(int i=0;i<keep;i++){int u=tmp[i];path[hi++]=u;occ[u]=1;for(int j=0;j<6;j++)cnt[nbr[u][j]]++;}
      nodes=0; budget=(long long)B*(1+rnd(4)); dfs();
      for(int i=lo;i<hi;i++){int u=path[i];occ[u]=0;for(int j=0;j<6;j++)cnt[nbr[u][j]]--;}
    }
  }
  save();
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,it);
  printf("%d\n",bestlen);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)
static int nbr[N][6];
static int occ[N], cnt[N], path[N], plen;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
static int bestlen=0,best[N];
int main(int argc,char**argv){
  double T=argc>1?atof(argv[1]):5; int mode=argc>2?atoi(argv[2]):1; rs=argc>3?strtoull(argv[3],0,10):1;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%X,y,z); nbr[v][k++]=vid((x+X-1)%X,y,z);
    nbr[v][k++]=vid(x,(y+1)%Y,z); nbr[v][k++]=vid(x,(y+Y-1)%Y,z);
    nbr[v][k++]=vid(x,y,(z+1)%Z); nbr[v][k++]=vid(x,y,(z+Z-1)%Z);}
  clock_t t0=clock(); long long runs=0; long long sumlen=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<T){
    runs++;
    memset(occ,-1,sizeof(occ)); memset(cnt,0,sizeof(cnt)); plen=0;
    int s=rnd(N); occ[s]=0; path[plen++]=s; for(int k=0;k<6;k++)cnt[nbr[s][k]]++;
    while(1){
      int e=path[plen-1]; int cand[6],nc=0;
      for(int i=0;i<6;i++){int u=nbr[e][i]; if(occ[u]<0&&cnt[u]==1)cand[nc++]=u;}
      if(!nc)break;
      int pick;
      if(mode==1) pick=cand[rnd(nc)];
      else{
        int bs=-1,bv=-1,bc=0;
        for(int i=0;i<nc;i++){int u=cand[i];int o=0;
          for(int k=0;k<6;k++){int w=nbr[u][k]; if(occ[w]<0&&cnt[w]==1)o++;}
          /* careful: cnt[w]==1 means w adjacent only to u? u not in path yet; cnt[w] counts path nbrs. w must have only u */
          if(mode==2){ if(bs<0||o<bs){bs=o;bv=u;bc=1;} else if(o==bs){bc++; if(rnd(bc)==0)bv=u;} }
          else { if(bs<0||o>bs){bs=o;bv=u;bc=1;} else if(o==bs){bc++; if(rnd(bc)==0)bv=u;} }
        }
        pick=bv;
      }
      occ[pick]=plen; path[plen++]=pick; for(int k=0;k<6;k++)cnt[nbr[pick][k]]++;
    }
    sumlen+=plen;
    if(plen>bestlen){bestlen=plen;memcpy(best,path,sizeof(int)*plen);}
  }
  printf("mode=%d runs=%lld avg=%.2f best=%d\n",mode,runs,(double)sumlen/runs,bestlen);
  FILE*f=fopen("greedy_best.txt","w"); for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);} fclose(f);
  return 0;
}

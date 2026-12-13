#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define X 7
#define Y 8
#define Z 9
#define N (X*Y*Z)
static int nbr[N][6];
static int occ[N], cnt[N];
static int path[2*N]; static int lo,hi; /* path[lo..hi-1] */
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline int vid(int x,int y,int z){return (x*Y+y)*Z+z;}
static int bestlen=0,best[N];
static int extcount(int e){int c=0;for(int i=0;i<6;i++){int u=nbr[e][i];if(occ[u]<0&&cnt[u]==1)c++;}return c;}
static void push(int u,int atfront){ if(atfront){path[--lo]=u;} else {path[hi++]=u;} occ[u]=1; for(int k=0;k<6;k++)cnt[nbr[u][k]]++; }
int main(int argc,char**argv){
  double T=argc>1?atof(argv[1]):5; int mode=argc>2?atoi(argv[2]):1; rs=argc>3?strtoull(argv[3],0,10):1;
  for(int x=0;x<X;x++)for(int y=0;y<Y;y++)for(int z=0;z<Z;z++){int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%X,y,z); nbr[v][k++]=vid((x+X-1)%X,y,z);
    nbr[v][k++]=vid(x,(y+1)%Y,z); nbr[v][k++]=vid(x,(y+Y-1)%Y,z);
    nbr[v][k++]=vid(x,y,(z+1)%Z); nbr[v][k++]=vid(x,y,(z+Z-1)%Z);}
  clock_t t0=clock(); long long runs=0,sumlen=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<T){
    runs++;
    memset(occ,-1,sizeof(occ)); memset(cnt,0,sizeof(cnt));
    lo=N; hi=N; int s=rnd(N); push(s,0);
    while(1){
      int f=path[lo], b=path[hi-1];
      int cf=extcount(f), cb=extcount(b);
      int atfront; int e;
      if(cf==0&&cb==0)break;
      if(cf==0){atfront=0;e=b;}
      else if(cb==0){atfront=1;e=f;}
      else{
        if(mode==1){ atfront = (cf<cb)?1:((cb<cf)?0:(rnd(2)?1:0)); }
        else if(mode==2){ atfront = (cf>cb)?1:((cb>cf)?0:(rnd(2)?1:0)); }
        else { atfront = rnd(2); }
        e = atfront?f:b;
      }
      int cand[6],nc=0;
      for(int i=0;i<6;i++){int u=nbr[e][i]; if(occ[u]<0&&cnt[u]==1)cand[nc++]=u;}
      if(!nc){ /* shouldn't happen */ break;}
      int pick;
      if(mode==3) pick=cand[rnd(nc)];
      else { /* pick candidate with min onward extensions */
        int bs=-1,bv=cand[0],bc=0;
        for(int i=0;i<nc;i++){int u=cand[i];int o=0;
          /* simulate: u becomes path member; count w with occ<0, cnt[w]==1, w nbr u, w!=e... approximate */
          for(int k=0;k<6;k++){int w=nbr[u][k]; if(w==e)continue; if(occ[w]<0&&cnt[w]==1)o++;}
          if(bs<0||o<bs){bs=o;bv=u;bc=1;} else if(o==bs){bc++; if(rnd(bc)==0)bv=u;}
        }
        pick=bv;
      }
      push(pick,atfront);
    }
    int len=hi-lo; sumlen+=len;
    if(len>bestlen){bestlen=len; memcpy(best,path+lo,sizeof(int)*len);}
  }
  printf("mode=%d runs=%lld avg=%.2f best=%d\n",mode,runs,(double)sumlen/runs,bestlen);
  FILE*f=fopen("g2.txt","w"); for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/(Y*Z),(v/Z)%Y,v%Z);} fclose(f);
  return 0;
}

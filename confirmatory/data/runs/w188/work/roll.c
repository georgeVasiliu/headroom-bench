#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)

int nb[NV][6];
int cnt[NV];
char inpath[NV];
int path[NV], plen;
int best[NV], bestlen;
int freeCount;
int D;   /* rollout depth limit */
const char*outf;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long rnd(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}

static inline void addv(int v){
  if(cnt[v]==0) freeCount--;
  inpath[v]=1; path[plen++]=v;
  for(int i=0;i<6;i++){int u=nb[v][i]; if(cnt[u]==0) freeCount--; cnt[u]++;}
}
static inline void remv(int v){
  plen--; inpath[v]=0;
  for(int i=0;i<6;i++){int u=nb[v][i]; cnt[u]--; if(cnt[u]==0) freeCount++;}
  if(cnt[v]==0) freeCount++;
}
static inline int fcount(int w){
  int c=0;
  for(int i=0;i<6;i++){int u=nb[w][i]; if(!inpath[u]&&cnt[u]==0) c++;}
  return c;
}
static void save(void){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<bestlen;i++){int v=best[i];fprintf(f,"%d %d %d\n",v/NY/NZ,(v/NZ)%NY,v%NZ);}
  fclose(f);
}
static int added[NV];
/* deterministic warnsdorff rollout from current end e; returns final plen */
static int rollout(int e,int lim){
  int n=0,cur=e;
  while(n<lim){
    int bw=-1,bs=99;
    for(int i=0;i<6;i++){int w=nb[cur][i]; if(!inpath[w]&&cnt[w]==1){int s=fcount(w); if(s<bs){bs=s;bw=w;}}}
    if(bw<0)break;
    addv(bw); added[n++]=bw; cur=bw;
  }
  int L=plen;
  for(int i=n-1;i>=0;i--) remv(added[i]);
  return L;
}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]);
  D=atoi(argv[2]);
  if(argc>3) rngstate=(unsigned long long)atoll(argv[3])*2654435761ULL+12345;
  outf=argv[4];
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  bestlen=0;
  clock_t t0=clock();
  long long runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    plen=0; memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath)); freeCount=NV;
    addv((int)(rnd()%(unsigned)NV));
    while(1){
      if(plen>bestlen){bestlen=plen;memcpy(best,path,sizeof(int)*plen);save();}
      int e=path[plen-1];
      int cand[6],k=0;
      for(int i=0;i<6;i++){int w=nb[e][i]; if(!inpath[w]&&cnt[w]==1)cand[k++]=w;}
      if(k==0)break;
      int bl=-1,bw=-1,nbw=0;
      int wsel[6];
      for(int i=0;i<k;i++){
        int w=cand[i];
        addv(w); int L=rollout(w,D); remv(w);
        if(L>bl){bl=L;bw=w;nbw=1;wsel[0]=w;}
        else if(L==bl){wsel[nbw++]=w;}
      }
      if(nbw>1) bw=wsel[rnd()%nbw];
      addv(bw);
    }
    if(plen>bestlen){bestlen=plen;memcpy(best,path,sizeof(int)*plen);save();}
    runs++;
  }
  fprintf(stderr,"best=%d runs=%lld time=%.2f D=%d\n",bestlen,runs,(double)(clock()-t0)/CLOCKS_PER_SEC,D);
  return 0;
}

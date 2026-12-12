#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define DX 7
#define DY 8
#define DZ 9
#define N 504

static int nb[N][6];
static int pos[N];
static int cnt[N];
static int path[N];
static int best[N];
static int bestlen=0;
static int len;

static inline int idx(int x,int y,int z){return (x*DY+y)*DZ+z;}
static inline void dec(int x,int y,int z){ path[len++]=idx(x,y,z);}

static void build(void){
  for(int x=0;x<DX;x++)for(int y=0;y<DY;y++)for(int z=0;z<DZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%DX,y,z);
    nb[v][k++]=idx((x+DX-1)%DX,y,z);
    nb[v][k++]=idx(x,(y+1)%DY,z);
    nb[v][k++]=idx(x,(y+DY-1)%DY,z);
    nb[v][k++]=idx(x,y,(z+1)%DZ);
    nb[v][k++]=idx(x,y,(z+DZ-1)%DZ);
  }
}

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

static void add_vertex(int v){
  path[len++]=v; pos[v]=len-1;
  for(int i=0;i<6;i++) cnt[nb[v][i]]++;
}
static void remove_tail(void){
  int v=path[--len]; pos[v]=-1;
  for(int i=0;i<6;i++) cnt[nb[v][i]]--;
}
static void reverse_path(void){
  for(int i=0;i<len;i++){ int v=path[len-1-i]; path[len-1-i]=path[i]; path[i]=v; }
  for(int i=0;i<len;i++) pos[path[i]]=i;
}
static int cands(int *out){
  int e=path[len-1],n=0;
  for(int i=0;i<6;i++){int v=nb[e][i]; if(pos[v]<0 && cnt[v]==1) out[n++]=v;}
  return n;
}
static void record(void){
  if(len>bestlen){bestlen=len; memcpy(best,path,sizeof(int)*len);
    FILE*f=fopen("/work/c/best.txt","w");
    for(int i=0;i<bestlen;i++){int v=best[i];int z=v%DZ;int y=(v/DZ)%DY;int x=v/(DZ*DY);fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f);
  }
}
static void greedy_extend_both(int buf[6]){
  for(;;){
    int n=cands(buf);
    if(n){ add_vertex(buf[rnd(n)]); continue; }
    reverse_path();
    n=cands(buf);
    if(n){ add_vertex(buf[rnd(n)]); continue; }
    reverse_path();
    break;
  }
}

int main(int argc,char**argv){
  build();
  double T = argc>1? atof(argv[1]) : 20.0;
  rngstate ^= (unsigned long long)time(NULL)*2654435761ULL;
  memset(pos,-1,sizeof(pos));
  int buf[6];
  clock_t t0=clock();
  long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < T){
    // start fresh
    int v=rnd(N);
    len=0; memset(pos,-1,sizeof(pos)); memset(cnt,0,sizeof(cnt));
    add_vertex(v);
    for(;;){
      greedy_extend_both(buf);
      record();
      iters++;
      // kick: remove random tail
      int k=1+rnd(6);
      if(k>=len) k=len-1;
      while(k-- && len>1) remove_tail();
    }
  }
  fprintf(stderr,"best=%d iters=%lld\n",bestlen,iters);
  return 0;
}

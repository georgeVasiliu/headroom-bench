#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static unsigned char inS[N];
static int cnt[N];
static int path[N], bestPath[N], best;
static int zeroCount;
static unsigned long long rs;
static clock_t t0;
static double tlimit;
static char outfile[256]="best.txt";

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int idx(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static inline int rnd(int n){ return (int)(xr()% (unsigned)n); }

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    nb[v][k++]=idx((x+1)%NX,y,z);
    nb[v][k++]=idx((x+NX-1)%NX,y,z);
    nb[v][k++]=idx(x,(y+1)%NY,z);
    nb[v][k++]=idx(x,(y+NY-1)%NY,z);
    nb[v][k++]=idx(x,y,(z+1)%NZ);
    nb[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
static void savebest(void){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<best;i++){ int v=bestPath[i];
    fprintf(f,"%d %d %d\n", v/(NY*NZ), (v/NZ)%NY, v%NZ); }
  fclose(f);
}
static void reset(void){ memset(inS,0,N); memset(cnt,0,N*sizeof(int)); zeroCount=N; }
static inline void push(int v){
  if(cnt[v]==0) zeroCount--;
  inS[v]=1;
  for(int i=0;i<6;i++){ int u=nb[v][i]; cnt[u]++; if(!inS[u]&&cnt[u]==1) zeroCount--; }
}
static inline void pop(int v){
  for(int i=0;i<6;i++){ int u=nb[v][i]; if(!inS[u]&&cnt[u]==1) zeroCount++; cnt[u]--; }
  inS[v]=0;
  if(cnt[v]==0) zeroCount++;
}

/* number of free onward options for candidate w (w not in S, cnt[w]==1, cur=last) */
static inline int options(int w,int cur){
  int o=0;
  for(int j=0;j<6;j++){ int u=nb[w][j]; if(u!=cur && !inS[u] && cnt[u]==0) o++; }
  return o;
}

/* greedy randomized extension from current end; returns final length */
static int grow(int s,int noise){
  for(;;){
    int cur=path[s-1];
    int cand[6],opt[6],nc=0;
    for(int i=0;i<6;i++){ int w=nb[cur][i]; if(!inS[w]&&cnt[w]==1){ cand[nc]=w; opt[nc]=options(w,cur); nc++; } }
    if(!nc) return s;
    /* pick min options with random tie break */
    int bi=0,bv=opt[0]+(noise?rnd(noise):0);
    for(int i=1;i<nc;i++){ int v=opt[i]+(noise?rnd(noise):0); if(v<bv){bv=v;bi=i;} }
    int w=cand[bi];
    push(w); path[s]=w; s++;
  }
}

int main(int argc,char**argv){
  tlimit = argc>1? atof(argv[1]) : 10.0;
  if(argc>2) strncpy(outfile,argv[2],255);
  rs = argc>3? strtoull(argv[3],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  build(); t0=clock(); best=0;
  /* initial: many randomized greedy runs */
  for(int rep=0; rep<400; rep++){
    reset();
    int start=rnd(N), s=0;
    path[s++]=start; push(start);
    s=grow(s,1+ (rep%3));
    if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest(); }
  }
  printf("greedy init best %d t=%.2f\n",best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
  long long it=0;
  int m=best;
  /* load best into state */
  reset();
  for(int i=0;i<m;i++) push(bestPath[i]);
  memcpy(path,bestPath,m*sizeof(int));
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    it++;
    int mode = rnd(10);
    int rev = (mode<3);
    if(mode==9){ /* full random restart */
      reset(); int start=rnd(N); int s=0; path[s++]=start; push(start); s=grow(s,1+rnd(3));
      if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest();
        printf("it %lld best %d t=%.2f\n",it,best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
      m=s; continue;
    }
    if(rev){ /* reverse current path */
      for(int i=0;i<m;i++) pop(path[i]);
      for(int i=0;i<m;i++) path[i]=bestPath[m-1-i];
      for(int i=0;i<m;i++) push(path[i]);
    }
    /* truncate */
    int keep;
    int back = 1+rnd(m-1);
    if(rnd(2)) keep = m - back; else keep = m - rnd(40 < m ? 40 : m-1);
    if(keep<1) keep=1;
    if(keep>m) keep=m;
    for(int i=m-1;i>=keep;i--) pop(path[i]);
    int s=grow(keep, 1+rnd(4));
    if(s>best){ best=s; memcpy(bestPath,path,s*sizeof(int)); savebest();
      printf("it %lld best %d t=%.2f\n",it,best,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
    /* keep current solution as s (diversification), but reload best if we got much shorter */
    if(s < best-40 || rnd(50)==0){
      for(int i=s-1;i>=0;i--) pop(path[i]);
      reset(); m=best; for(int i=0;i<m;i++) push(bestPath[i]); memcpy(path,bestPath,m*sizeof(int));
    } else m=s;
    if((it&1023)==0) fprintf(stderr,"it %lld best %d m %d t %.1f\n",it,best,m,(double)(clock()-t0)/CLOCKS_PER_SEC);
  }
  printf("FINAL best %d iters %lld\n",best,it);
  savebest();
  return 0;
}

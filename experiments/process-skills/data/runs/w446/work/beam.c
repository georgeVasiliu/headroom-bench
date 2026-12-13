#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504
#define MASK 1023
#define NW 8   /* 8*64 = 512 >= 504 */

static uint64_t adjm[N][NW];
static int adj[N][6];

static inline int pc_and(const uint64_t*a,const uint64_t*b){
  return __builtin_popcountll(a[0]&b[0])+__builtin_popcountll(a[1]&b[1])
        +__builtin_popcountll(a[2]&b[2])+__builtin_popcountll(a[3]&b[3])
        +__builtin_popcountll(a[4]&b[4])+__builtin_popcountll(a[5]&b[5])
        +__builtin_popcountll(a[6]&b[6])+__builtin_popcountll(a[7]&b[7]);
}
typedef struct { uint64_t S[NW]; short front,back,len; } State;

static State *cur,*nxt;
static int curN, nxtN;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned long long)k); }

/* candidate list at endpoint e for state S: w not in S, popcount(adjm[w]&S)==1 */
static inline int cands(const uint64_t*S,int e,int*out){
  int n=0;
  for(int k=0;k<6;k++){ int w=adj[e][k];
    if(!((S[w>>6]>>(w&63))&1ULL) && pc_and(adjm[w],S)==1) out[n++]=w; }
  return n;
}
static void setbit(uint64_t*S,int v){ S[v>>6]|=1ULL<<(v&63); }

static int bestLen=0; static uint64_t bestS[NW]; static int bestFront=0;

static int noiseLevel=0;
static double t0g=0;

static void saveBest(const char*fn){
  if(bestLen==0) return;
  /* reconstruct path from bestS starting at bestFront */
  int path[N]; int m=0; int prev=-1,cur=bestFront;
  while(1){
    path[m++]=cur;
    int nx=-1;
    for(int k=0;k<6;k++){ int w=adj[cur][k]; if(w==prev) continue;
      if((bestS[w>>6]>>(w&63))&1ULL){ nx=w; break; } }
    if(nx<0) break;
    prev=cur; cur=nx;
    if(m>N) break;
  }
  FILE*f=fopen(fn,"w");
  for(int i=0;i<m;i++){ int v=path[i]; int z=v%NZ; int y=(v/NZ)%NY; int x=v/(NZ*NY);
    fprintf(f,"%d %d %d\n",x,y,z); }
  fclose(f);
}

/* beam search run; returns best length found (updates globals) */
static int beam(int W,double tlimit,double*tend){
  curN=0;
  /* initialize with all N single-vertex states? too many; pick random subset + all */
  for(int v=0;v<N;v++){
    if(curN>=W) break;
    State*s=&cur[curN++];
    memset(s->S,0,sizeof(s->S)); setbit(s->S,v); s->front=v; s->back=v; s->len=1;
  }
  int best=0;
  for(int level=1;;level++){
    if(curN==0) break;
    if(getenv("VERB")) fprintf(stderr,"level %d len=%d n=%d\n",level,cur[0].len,curN);
    /* record best of current level (all same len) */
    if(cur[0].len>best){ best=cur[0].len; if(best>bestLen){ bestLen=best; memcpy(bestS,cur[0].S,sizeof(bestS)); bestFront=cur[0].front; saveBest("/work/best.txt"); } }
    { struct timespec tt; clock_gettime(CLOCK_MONOTONIC,&tt); *tend=tt.tv_sec+1e-9*tt.tv_nsec; }
    if(*tend-t0g>tlimit) break;
    /* expand */
    nxtN=0;
    int cap = W*14;
    int *score = malloc(sizeof(int)*cap);
    for(int i=0;i<curN;i++){
      State*s=&cur[i];
      int c[6];
      for(int side=0;side<2;side++){
        int e = side? s->back : s->front;
        int nc=cands(s->S,e,c);
        for(int j=0;j<nc;j++){
          if(nxtN>=cap) break;
          int w=c[j];
          State*t=&nxt[nxtN];
          memcpy(t->S,s->S,sizeof(s->S)); setbit(t->S,w);
          t->front = side? s->front : w;
          t->back  = side? w : s->back;
          t->len = s->len+1;
          /* heuristic score: total extension options at both endpoints */
          int cc[6];
          int h = cands(t->S,t->front,cc) + cands(t->S,t->back,cc);
          if(noiseLevel==1) h = -h;
          else if(noiseLevel==2) h = ri(1000);
          else if(noiseLevel==3) h = h*16 + ri(noiseLevel);
          score[nxtN]=h;
          nxtN++;
        }
      }
    }
    if(nxtN==0) break;
    if(nxtN>W){
      /* partial selection: keep W best by score (use quickselect-ish via nth_element substitute) */
      /* simple approach: bucket sort by score (scores small) */
      int maxs=0; for(int i=0;i<nxtN;i++) if(score[i]>maxs) maxs=score[i];
      if(maxs>200000) maxs=200000;
      int *cntb=calloc((size_t)maxs+2,sizeof(int));
      for(int i=0;i<nxtN;i++){ int s=score[i]; if(s>maxs)s=maxs; cntb[s]++; }
      int *startb=malloc(sizeof(int)*((size_t)maxs+2)); int acc=0;
      for(int s=maxs;s>=0;s--){ startb[s]=acc; acc+=cntb[s]; }
      State*sel=malloc(sizeof(State)*W);
      int *posb=calloc((size_t)maxs+2,sizeof(int));
      for(int i=0;i<nxtN;i++){ int s=score[i]; if(s>maxs)s=maxs;
        int p=startb[s]+posb[s]++;
        if(p<W) sel[p]=nxt[i]; }
      memcpy(cur,sel,sizeof(State)*W);
      curN=W;
      free(sel); free(cntb); free(startb); free(posb);
    } else {
      memcpy(cur,nxt,sizeof(State)*nxtN); curN=nxtN;
    }
    free(score);
  }
  return best;
}

int main(int argc,char**argv){
  double tlimit = argc>1? atof(argv[1]) : 10.0;
  int W = argc>2? atoi(argv[2]) : 500;
  int seed = argc>3? atoi(argv[3]) : 1;
  noiseLevel = argc>4? atoi(argv[4]) : 0;
  rs = (unsigned long long)seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int c=0;
    adj[v][c++]=((x+1)%NX*NY+y)*NZ+z;
    adj[v][c++]=((x+NX-1)%NX*NY+y)*NZ+z;
    adj[v][c++]=(x*NY+(y+1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+(y+NY-1)%NY)*NZ+z;
    adj[v][c++]=(x*NY+y)*NZ+(z+1)%NZ;
    adj[v][c++]=(x*NY+y)*NZ+(z+NZ-1)%NZ;
  }
  memset(adjm,0,sizeof(adjm));
  for(int v=0;v<N;v++) for(int k=0;k<6;k++){ int w=adj[v][k]; adjm[v][w>>6]|=1ULL<<(w&63); }
  int cap = W*16+16;
  cur=malloc(sizeof(State)*cap); nxt=malloc(sizeof(State)*cap);
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0=ts.tv_sec+1e-9*ts.tv_nsec; t0g=t0;
  double tend=t0;
  int best=beam(W,tlimit,&tend);
  printf("BEAM best=%d global=%d\n",best,bestLen);
  return 0;
}

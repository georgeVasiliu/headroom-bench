#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 504
#define W 8
static const int D[3]={7,8,9};
static int IDX[7][8][9];
static int CX[N],CY[N],CZ[N];
static uint64_t NM[N][W];
static int NBL[N][6];

static inline int inS(const uint64_t*S,int v){return (S[v>>6]>>(v&63))&1;}
static inline void setbit(uint64_t*S,int v){S[v>>6]|=1ULL<<(v&63);}
static inline void clrbit(uint64_t*S,int v){S[v>>6]&=~(1ULL<<(v&63));}

static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndn(int n){return (int)(rnd()% (uint64_t)n);}

static int cand(int v,const uint64_t*S,int*out){
  int c=0; uint64_t vb[W]={0}; vb[v>>6]=1ULL<<(v&63);
  for(int i=0;i<6;i++){int u=NBL[v][i]; if(inS(S,u))continue;
    int ok=1;
    for(int w=0;w<W;w++) if((NM[u][w]&S[w])!=vb[w]){ok=0;break;}
    if(ok)out[c++]=u;}
  return c;
}
static inline void push(int*path,int*len,uint64_t*S,int v){path[*len]=v;(*len)++;setbit(S,v);}

int bestlen=0; int bestpath[N];

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++) fprintf(f,"%d %d %d\n",CX[bestpath[i]],CY[bestpath[i]],CZ[bestpath[i]]);
  fclose(f);
}

/* grow: extend at both ends (reverse when tail stuck). lookahead heuristic weight */
static int grow(int*path,int len,uint64_t*S,int lookahead){
  int buf[6];
  if(len==0) push(path,&len,S,rndn(N));
  while(1){
    int c=cand(path[len-1],S,buf);
    if(c==0){ /* reverse and retry */
      for(int i=0,j=len-1;i<j;i++,j--){int t=path[i];path[i]=path[j];path[j]=t;}
      c=cand(path[len-1],S,buf);
      if(c==0) return len;
    }
    int pick;
    if(lookahead){
      int bestc=99,bi=buf[rndn(c)];
      for(int i=0;i<c;i++){
        uint64_t T[W]; memcpy(T,S,sizeof(T)); setbit(T,buf[i]);
        int b2[6]; int c2=cand(buf[i],T,b2);
        if(c2<bestc || (c2==bestc && (rnd()&1))){bestc=c2;bi=buf[i];}
      }
      pick=bi;
    } else pick=buf[rndn(c)];
    push(path,&len,S,pick);
  }
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 10.0;
  int lookahead = argc>2? atoi(argv[2]) : 0;
  int mode = argc>3? atoi(argv[3]) : 0;
  if(argc>4) rngs = strtoull(argv[4],0,10)*2654435761ULL+12345;
  int n=0;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){IDX[x][y][z]=n;CX[n]=x;CY[n]=y;CZ[n]=z;n++;}
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=IDX[x][y][z],k=0;
    int nb[6][3]={{((x+1)%7),y,z},{((x+6)%7),y,z},{x,(y+1)%8,z},{x,(y+7)%8,z},{x,y,(z+1)%9},{x,y,(z+8)%9}};
    for(int i=0;i<6;i++){int u=IDX[nb[i][0]][nb[i][1]][nb[i][2]];NBL[v][k++]=u;NM[v][u>>6]|=1ULL<<(u&63);}
  }
  double t0=now(), dead=t0+tl;
  int path[N],tmp[N]; uint64_t S[W],TS[W];
  int len=0;
  long long iters=0, restarts=0;
  while(now()<dead){
    /* fresh random greedy start */
    memset(S,0,sizeof(S)); len=0;
    push(path,&len,S,rndn(N));
    len=grow(path,len,S,lookahead);
    restarts++;
    if(len>bestlen){bestlen=len;memcpy(bestpath,path,len*sizeof(int));save();}
    int fail=0;
    while(fail<400 && now()<dead){
      iters++;
      memcpy(tmp,path,len*sizeof(int));
      int k;
      if(mode==0){ k = len - 1 - (int)(rnd()%4); if(k<0)k=0; if(rnd()%4==0) k=rndn(len+1);}
      else { k = rndn(len+1); }
      if(k>len)k=len;
      memset(TS,0,sizeof(TS));
      for(int i=0;i<k;i++) setbit(TS,tmp[i]);
      int nl=grow(tmp,k,TS,lookahead);
      if(nl>=len){ memcpy(path,tmp,nl*sizeof(int)); len=nl; memcpy(S,TS,sizeof(S));
        if(len>bestlen){bestlen=len;memcpy(bestpath,path,len*sizeof(int));save();fprintf(stderr,"%d %.1f\n",bestlen,now()-t0);}
        fail=0;
      } else fail++;
    }
    /* restart from best */
    memcpy(path,bestpath,bestlen*sizeof(int)); len=bestlen; memset(S,0,sizeof(S));
    for(int i=0;i<len;i++) setbit(S,path[i]);
  }
  printf("best %d iters %lld restarts %lld\n",bestlen,iters,restarts);
  return 0;
}

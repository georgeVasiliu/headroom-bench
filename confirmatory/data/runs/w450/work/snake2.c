#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 504
#define W 8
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
static int bestlen=0; static int bestpath[N];
static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<bestlen;i++) fprintf(f,"%d %d %d\n",CX[bestpath[i]],CY[bestpath[i]],CZ[bestpath[i]]);
  fclose(f);
}
/* extend greedily at either end (reverse if stuck) */
static int grow(int*path,int len,uint64_t*S){
  int buf[6];
  if(len==0){ path[0]=rndn(N); setbit(S,path[0]); len=1; }
  while(1){
    int c=cand(path[len-1],S,buf);
    if(c==0){
      for(int i=0,j=len-1;i<j;i++,j--){int t=path[i];path[i]=path[j];path[j]=t;}
      c=cand(path[len-1],S,buf);
      if(c==0) return len;
    }
    int v=buf[rndn(c)];
    path[len++]=v; setbit(S,v);
  }
}
/* try one insertion of a vertex between two consecutive path vertices */
static int pos[N];
static int insert_one(int*path,int len,uint64_t*S){
  int order[N],cnt=0;
  for(int v=0;v<N;v++) if(!inS(S,v)) order[cnt++]=v;
  for(int i=cnt-1;i>0;i--){int j=rndn(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
  for(int oi=0;oi<cnt;oi++){
    int u=order[oi];
    int a=-1,b=-1,k=0;
    for(int w=0;w<W;w++){
      uint64_t x=NM[u][w]&S[w];
      while(x){int bit=__builtin_ctzll(x);x&=x-1;int nb=(w<<6)+bit;if(k==0)a=nb;else b=nb;k++;if(k>2)break;}
      if(k>2)break;
    }
    if(k!=2) continue;
    int pa=pos[a],pb=pos[b];
    if(pa>pb){int t=pa;pa=pb;pb=t;}
    if(pb!=pa+1) continue;
    /* insert u after pa */
    for(int i=len;i>pb;i--){path[i]=path[i-1];pos[path[i]]=i;}
    path[pb]=u;pos[u]=pb;len++;setbit(S,u);
    return len;
  }
  return len;
}
/* full local closure: alternate growth and insertions */
static int improve(int*path,int len,uint64_t*S){
  while(1){
    len=grow(path,len,S);
    for(int i=0;i<len;i++) pos[path[i]]=i;
    int nl=insert_one(path,len,S);
    if(nl==len) return len;
    len=nl;
  }
}
int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 10.0;
  if(argc>2) rngs = strtoull(argv[2],0,10)*2654435761ULL+12345;
  int n=0;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){IDX[x][y][z]=n;CX[n]=x;CY[n]=y;CZ[n]=z;n++;}
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=IDX[x][y][z],k=0;
    int nb[6][3]={{((x+1)%7),y,z},{((x+6)%7),y,z},{x,(y+1)%8,z},{x,(y+7)%8,z},{x,y,(z+1)%9},{x,y,(z+8)%9}};
    for(int i=0;i<6;i++){int u=IDX[nb[i][0]][nb[i][1]][nb[i][2]];NBL[v][k++]=u;NM[v][u>>6]|=1ULL<<(u&63);}
  }
  double t0=now(), dead=t0+tl;
  int path[N],tmp[N]; uint64_t S[W],TS[W];
  int len=0; long long iters=0,restarts=0;
  while(now()<dead){
    memset(S,0,sizeof(S)); len=0;
    path[0]=rndn(N); setbit(S,path[0]); len=1;
    len=improve(path,len,S);
    restarts++;
    if(len>bestlen){bestlen=len;memcpy(bestpath,path,len*sizeof(int));save();fprintf(stderr,"%d %.2f\n",bestlen,now()-t0);}
    int fail=0;
    while(fail<2000 && now()<dead){
      iters++;
      memcpy(tmp,path,len*sizeof(int));
      int k;
      if(rnd()%3==0) k=rndn(len+1); else { k=len-1-(int)(rnd()%5); if(k<0)k=0; }
      memset(TS,0,sizeof(TS));
      for(int i=0;i<k;i++) setbit(TS,tmp[i]);
      int nl=improve(tmp,k,TS);
      if(nl>=len){
        memcpy(path,tmp,nl*sizeof(int)); len=nl; memcpy(S,TS,sizeof(S));
        if(len>bestlen){bestlen=len;memcpy(bestpath,path,len*sizeof(int));save();fprintf(stderr,"%d %.2f\n",bestlen,now()-t0);}
        fail=0;
      } else fail++;
    }
    memcpy(path,bestpath,bestlen*sizeof(int)); len=bestlen; memset(S,0,sizeof(S));
    for(int i=0;i<len;i++) setbit(S,path[i]);
  }
  printf("best %d iters %lld restarts %lld\n",bestlen,iters,restarts);
  return 0;
}

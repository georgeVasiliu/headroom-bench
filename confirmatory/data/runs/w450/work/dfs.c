#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 504
#define W 8
static int IDX[7][8][9]; static int CX[N],CY[N],CZ[N];
static uint64_t NM[N][W]; static int NBL[N][6];
static inline int inS(const uint64_t*S,int v){return (S[v>>6]>>(v&63))&1;}
static inline void setbit(uint64_t*S,int v){S[v>>6]|=1ULL<<(v&63);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static uint64_t rngs=88172645463325252ULL;
static inline uint64_t rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndn(int n){return (int)(rnd()% (uint64_t)n);}
static int cand(int v,const uint64_t*S,int*out){
  int c=0; uint64_t vb[W]={0}; vb[v>>6]=1ULL<<(v&63);
  for(int i=0;i<6;i++){int u=NBL[v][i]; if(inS(S,u))continue;
    int ok=1; for(int w=0;w<W;w++) if((NM[u][w]&S[w])!=vb[w]){ok=0;break;}
    if(ok)out[c++]=u;}
  return c;
}
static int bestlen=0,bestpath[N]; static int path[N];
static long long nodes=0, budget=0; static int warn=0;
static void save(void){FILE*f=fopen("/work/best.txt","w");for(int i=0;i<bestlen;i++)fprintf(f,"%d %d %d\n",CX[bestpath[i]],CY[bestpath[i]],CZ[bestpath[i]]);fclose(f);}
static void dfs(int len,uint64_t*S){
  if(++nodes>budget) return;
  if(len>bestlen){bestlen=len;memcpy(bestpath,path,len*sizeof(int));save();}
  int buf[6]; int c=cand(path[len-1],S,buf);
  if(c==0) return;
  int key[6];
  for(int i=0;i<c;i++){
    uint64_t T[W]; memcpy(T,S,sizeof(T)); setbit(T,buf[i]);
    int b2[6]; int c2=cand(buf[i],T,b2);
    key[i]= warn? c2*16+rndn(16) : (int)rndn(1000);
  }
  for(int i=1;i<c;i++){int k=buf[i],kk=key[i],j=i-1;while(j>=0&&key[j]>kk){buf[j+1]=buf[j];key[j+1]=key[j];j--;}buf[j+1]=k;key[j+1]=kk;}
  for(int i=0;i<c;i++){
    path[len]=buf[i]; setbit(S,buf[i]);
    dfs(len+1,S);
    S[buf[i]>>6]&=~(1ULL<<(buf[i]&63));
    if(nodes>budget) return;
  }
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0; budget=argc>2?atoll(argv[2]):100000; warn=argc>3?atoi(argv[3]):0;
  if(argc>4) rngs=strtoull(argv[4],0,10)*2654435761ULL+12345;
  int n=0;
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){IDX[x][y][z]=n;CX[n]=x;CY[n]=y;CZ[n]=z;n++;}
  for(int x=0;x<7;x++)for(int y=0;y<8;y++)for(int z=0;z<9;z++){
    int v=IDX[x][y][z],k=0;
    int nb[6][3]={{((x+1)%7),y,z},{((x+6)%7),y,z},{x,(y+1)%8,z},{x,(y+7)%8,z},{x,y,(z+1)%9},{x,y,(z+8)%9}};
    for(int i=0;i<6;i++){int u=IDX[nb[i][0]][nb[i][1]][nb[i][2]];NBL[v][k++]=u;NM[v][u>>6]|=1ULL<<(u&63);}
  }
  double t0=now(),dead=t0+tl; uint64_t S[W]; long long rounds=0;
  while(now()<dead){
    memset(S,0,sizeof(S)); int s=rndn(N); path[0]=s; setbit(S,s);
    nodes=0; dfs(1,S); rounds++;
  }
  printf("best %d rounds %lld\n",bestlen,rounds);
  return 0;
}

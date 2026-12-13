#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 23
#define V (N*N)
#define MAXT 40000
#define MAXD 800
int T; int tri[MAXT][3]; int deg[V]; int tbv[V][MAXD];
unsigned char sel[V], tc[MAXT]; int c2[V]; int S; int bestS; unsigned char bestSel[V];
const char *outfile="/work/ls3_best.txt";
uint64_t rs=88172645463325252ULL;
static inline uint64_t xr(){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(uint64_t)n);}
static inline int vid(int x,int y){return x*N+y;}
void add_tri(int a,int b,int c){tri[T][0]=a;tri[T][1]=b;tri[T][2]=c;tbv[a][deg[a]++]=T;tbv[b][deg[b]++]=T;tbv[c][deg[c]++]=T;T++;}
void gen(){
 T=0;
 for(int x=0;x<N;x++)for(int y=0;y<N;y++){
  for(int dx=-N+1;dx<N;dx++)for(int dy=-N+1;dy<N;dy++){
   if(dx==0&&dy==0)continue;
   int bx=x+dx,by=y+dy,cx=x+3*dx,cy=y+3*dy;
   if(bx>=0&&bx<N&&by>=0&&by<N&&cx>=0&&cx<N&&cy>=0&&cy<N)
    add_tri(vid(x,y),vid(bx,by),vid(cx,cy));
  }
 }
 fprintf(stderr,"T=%d\n",T);
 int md=0;for(int v=0;v<V;v++)if(deg[v]>md)md=deg[v];
 fprintf(stderr,"maxdeg=%d\n",md);
 if(md>MAXD){fprintf(stderr,"MAXD too small\n");exit(1);}
}
void clear_all(){memset(sel,0,V);memset(tc,0,T);memset(c2,0,V*sizeof(int));S=0;}
void addv(int v){
 if(sel[v]||c2[v]!=0){fprintf(stderr,"bad add\n");exit(1);}
 sel[v]=1;S++;
 for(int k=0;k<deg[v];k++){
  int t=tbv[v][k];int old=tc[t];
  if(old==1){tc[t]=2;int w=-1;for(int j=0;j<3;j++){int u=tri[t][j];if(u!=v&&!sel[u]){w=u;break;}}c2[w]++;}
  else if(old==0){tc[t]=1;}
  else {fprintf(stderr,"infeasible add %d\n",old);exit(1);}
 }
}
void remv(int v){
 if(!sel[v]){fprintf(stderr,"bad rem\n");exit(1);}
 sel[v]=0;S--;
 for(int k=0;k<deg[v];k++){
  int t=tbv[v][k];int old=tc[t];
  if(old==2){tc[t]=1;int w=-1;for(int j=0;j<3;j++){int u=tri[t][j];if(u!=v&&!sel[u]){w=u;break;}}c2[w]--;}
  else if(old==1){tc[t]=0;}
  else {fprintf(stderr,"infeasible rem %d\n",old);exit(1);}
 }
}
int order[V];
void greedy_fill(){
 for(int i=0;i<V;i++)order[i]=i;
 for(int i=V-1;i>0;i--){int j=rnd(i+1);int tmp=order[i];order[i]=order[j];order[j]=tmp;}
 for(int i=0;i<V;i++){int v=order[i];if(!sel[v]&&c2[v]==0)addv(v);}
}
void save(){FILE*f=fopen(outfile,"w");for(int v=0;v<V;v++)if(bestSel[v])fprintf(f,"%d %d\n",v/N,v%N);fclose(f);}
void set_best(){bestS=S;memcpy(bestSel,sel,V);save();fprintf(stderr,"best %d\n",bestS);}
int main(int argc,char**argv){
 int seconds=argc>1?atoi(argv[1]):5;
 rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
 gen();clear_all();greedy_fill();bestS=0;if(S>bestS)set_best();
 time_t t0=time(0);long it=0;
 while(time(0)-t0<seconds){
  it++;
  int r=rnd(100);int k;
  if(r<50)k=1;else if(r<82)k=2;else if(r<95)k=3;else k=4;
  int rem[8],nr=0;
  while(nr<k){
   int v=rnd(V);if(!sel[v])continue;
   int dup=0;for(int j=0;j<nr;j++)if(rem[j]==v)dup=1;if(dup)continue;
   rem[nr++]=v;
  }
  for(int q=0;q<nr;q++)remv(rem[q]);
  greedy_fill();
  if(S>bestS)set_best();
 }
 fprintf(stderr,"done it=%ld best=%d\n",it,bestS);
 return 0;
}

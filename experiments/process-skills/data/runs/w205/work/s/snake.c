#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)

int adj[N][6];
static int idx(int x,int y,int z){return (x*NY+y)*NZ+z;}
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline unsigned rr(unsigned n){return (unsigned)(xr()%n);}

void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=idx(x,y,z),k=0;
    adj[v][k++]=idx((x+1)%NX,y,z);
    adj[v][k++]=idx((x+NX-1)%NX,y,z);
    adj[v][k++]=idx(x,(y+1)%NY,z);
    adj[v][k++]=idx(x,(y+NY-1)%NY,z);
    adj[v][k++]=idx(x,y,(z+1)%NZ);
    adj[v][k++]=idx(x,y,(z+NZ-1)%NZ);
  }
}
int onpath[N],blocked[N];
int pathbuf[N+2], *path=pathbuf+1; /* path[lo..hi] */
int lo,hi;
int best; int bestbuf[N]; int bestlen=0;

/* candidates for extension from vertex v: neighbors not on path with blocked==1 */
static inline int cand(int v,int*out){
  int c=0;
  for(int i=0;i<6;i++){int w=adj[v][i]; if(!onpath[w]&&blocked[w]==1) out[c++]=w;}
  return c;
}
static inline int onward(int v){ /* # neighbors w of v, !onpath[w], blocked[w]==0 */
  int c=0;
  for(int i=0;i<6;i++){int w=adj[v][i]; if(!onpath[w]&&blocked[w]==0) c++;}
  return c;
}
static void addv(int v){onpath[v]=1;for(int i=0;i<6;i++)blocked[adj[v][i]]++;}
static void remv(int v){onpath[v]=0;for(int i=0;i<6;i++)blocked[adj[v][i]]--;}

int main(int argc,char**argv){
  build();
  long long iters = argc>1?atoll(argv[1]):100000;
  clock_t t0=clock();
  int mode = argc>2?atoi(argv[2]):0; /* 0 random greedy, 1 warnsdorff */
  for(long long it=0; it<iters; it++){
    memset(onpath,0,sizeof onpath); memset(blocked,0,sizeof blocked);
    lo=hi=N/2+1;
    int s=(int)rr(N);
    path[lo]=s; addv(s);
    while(1){
      int c1[6],c2[6];
      int n1 = cand(path[lo],c1);
      int n2 = cand(path[hi],c2);
      if(n1==0&&n2==0) break;
      int fromfront;
      if(n1==0) fromfront=0; else if(n2==0) fromfront=1; else fromfront = rr(2);
      if(fromfront){
        int v;
        if(mode==0) v=c1[rr(n1)];
        else { int bv=c1[0],bc=onward(c1[0]); for(int i=1;i<n1;i++){int cc=onward(c1[i]); if(cc<bc){bc=cc;bv=c1[i];}} v=bv; }
        lo--; path[lo]=v; addv(v);
      } else {
        int v;
        if(mode==0) v=c2[rr(n2)];
        else { int bv=c2[0],bc=onward(c2[0]); for(int i=1;i<n2;i++){int cc=onward(c2[i]); if(cc<bc){bc=cc;bv=c2[i];}} v=bv; }
        hi++; path[hi]=v; addv(v);
      }
    }
    int len=hi-lo+1;
    if(len>bestlen){bestlen=len;memcpy(bestbuf,path+lo,len*sizeof(int));
      printf("iter %lld len %d\n",it,len);fflush(stdout);}
  }
  printf("BEST %d  time %.2f\n",bestlen,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best_greedy.txt","w");
  for(int i=0;i<bestlen;i++){int v=bestbuf[i];int z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY);fprintf(f,"%d %d %d\n",x,y,z);} 
  fclose(f);
  return 0;
}

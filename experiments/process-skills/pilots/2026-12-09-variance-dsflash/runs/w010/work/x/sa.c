#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static signed char cnt[N][N];
static int V4,V5,ne;
static int L4=8,L5=8;
static u64 rs;
static int mode=0; /* 0 general, 1 bipartite cut=38 */
static int cut=38;
static int bestE=0; static int bestU[3001],bestV[3001];
static inline u64 rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd64()%(u64)m); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int has(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static int count5(int a,int b){
  int c=0,i,j,na=0,nb=0;
  int la[80],lb[80];
  for(i=0;i<N;i++){ if(i!=b&&has(a,i)) la[na++]=i; if(i!=a&&has(b,i)) lb[nb++]=i; }
  for(i=0;i<nb;i++){ int w=lb[i];
    for(j=0;j<na;j++){ int y=la[j]; u64 m0,m1;
      if(w==y) continue;
      m0=adj[w][0]&adj[y][0]; m1=adj[w][1]&adj[y][1];
      if(a<64) m0&=~(1ULL<<a); else m1&=~(1ULL<<(a-64));
      if(b<64) m0&=~(1ULL<<b); else m1&=~(1ULL<<(b-64));
      c+=__builtin_popcountll(m0)+__builtin_popcountll(m1);
    } }
  return c;
}
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w"); int i;
  for(i=0;i<N;i++) for(int j=i+1;j<N;j++) if(has(i,j)) fprintf(f,"%d %d\n",i,j);
  fclose(f);
}
int main(int argc,char**argv){
  double T0,cool,tlimit;
  const char*out=argc>1?argv[1]:"/work/solution.txt";
  tlimit=argc>2?atof(argv[2]):20.0;
  mode=argc>3?atoi(argv[3]):0;
  if(argc>4) cut=atoi(argv[4]);
  int seed=argc>5?atoi(argv[5]):1;
  rs=1234567ULL*(u64)seed+987654321ULL; for(int i=0;i<8;i++) rnd64();
  memset(adj,0,sizeof(adj)); memset(cnt,0,sizeof(cnt)); V4=V5=ne=0; bestE=0;
  T0=3.0; cool=0.99995;
  clock_t t0=clock();
  long long moves=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    /* one annealing round */
    double T=T0;
    int a,b;
    for(int step=0;step<200000;step++){
      int dV4=0,dV5=0,de,delta;
      if(mode==1){ a=rndi(cut); b=cut+rndi(N-cut); if(a==b) continue; }
      else { a=rndi(N); b=rndi(N); if(a==b) continue; }
      if(has(a,b)){
        de=-1;
        for(int x=0;x<N;x++) if(x!=b&&has(a,x)){ if(cnt[x][b]==2) dV4--; }
        for(int y=0;y<N;y++) if(y!=a&&has(b,y)){ if(cnt[y][a]==2) dV4--; }
        if(mode==0) dV5=-count5(a,b);
      } else {
        de=1;
        for(int x=0;x<N;x++) if(has(a,x)){ if(cnt[x][b]==1) dV4++; }
        for(int y=0;y<N;y++) if(has(b,y)){ if(cnt[y][a]==1) dV4++; }
        if(mode==0) dV5=count5(a,b);
      }
      delta=L4*dV4+L5*dV5-de;
      if(delta<=0 || rndd()<exp(-(double)delta/T)){
        moves++;
        if(has(a,b)){
          adj[a][b>>6]&=~(1ULL<<(b&63)); adj[b][a>>6]&=~(1ULL<<(a&63));
          ne--;
          for(int x=0;x<N;x++) if(x!=b&&has(a,x)){ if(cnt[x][b]==2) V4--; cnt[x][b]--; cnt[b][x]=cnt[x][b]; }
          for(int y=0;y<N;y++) if(y!=a&&has(b,y)){ if(cnt[y][a]==2) V4--; cnt[y][a]--; cnt[a][y]=cnt[y][a]; }
          if(mode==0) V5-=count5(a,b);
        } else {
          adj[a][b>>6]|=1ULL<<(b&63); adj[b][a>>6]|=1ULL<<(a&63);
          ne++;
          for(int x=0;x<N;x++) if(x!=b&&has(a,x)){ if(cnt[x][b]==1) V4++; cnt[x][b]++; cnt[b][x]=cnt[x][b]; }
          for(int y=0;y<N;y++) if(y!=a&&has(b,y)){ if(cnt[y][a]==1) V4++; cnt[y][a]++; cnt[a][y]=cnt[y][a]; }
          if(mode==0) V5+=count5(a,b);
        }
        if(V4==0&&V5==0&&ne>bestE){ bestE=ne; savebest(out); fprintf(stderr,"best %d\n",ne); }
      }
      T*=cool; if(T<0.12) T=0.12;
      if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    }
    fprintf(stderr,"round done el %.1f best %d ne %d V4 %d V5 %d moves %lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE,ne,V4,V5,moves);
    if(bestE>0){ /* reinit from best */
      memset(adj,0,sizeof(adj)); memset(cnt,0,sizeof(cnt)); V4=V5=ne=0;
      FILE*f=fopen(out,"r"); int u,v;
      while(fscanf(f,"%d %d",&u,&v)==2){ adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); ne++; }
      fclose(f);
      for(int x=0;x<N;x++) for(int y=x+1;y<N;y++){ int c=0; for(int k=0;k<N;k++) if(has(x,k)&&has(y,k)) c++; cnt[x][y]=cnt[y][x]=c; if(c>=2) V4++; }
      if(mode==0){ V5=0; for(int x=0;x<N;x++) for(int y=x+1;y<N;y++) if(has(x,y)) V5+=count5(x,y); }
    }
  }
  fprintf(stderr,"final best %d\n",bestE);
  return 0;
}

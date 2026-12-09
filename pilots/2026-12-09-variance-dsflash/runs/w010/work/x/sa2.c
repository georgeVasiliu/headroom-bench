#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 77
typedef unsigned long long u64;
static int nbr[N][80], deg[N];
static signed char cnt[N][N];
static int V4,V5,ne;
static int L4=4,L5=4;
static u64 rs;
static int mode=0, cut=38;
static int bestE=0;
static const char*outf;
static inline u64 rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(rnd64()%(u64)m); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int has(int u,int v){ int i; for(i=0;i<deg[u];i++) if(nbr[u][i]==v) return 1; return 0; }
static inline void addnb(int u,int v){ nbr[u][deg[u]++]=v; }
static inline void delnb(int u,int v){ int i; for(i=0;i<deg[u];i++) if(nbr[u][i]==v){ nbr[u][i]=nbr[u][deg[u]-1]; deg[u]--; return; } }
static int count5(int a,int b){
  int c=0,i,j;
  for(i=0;i<deg[b];i++){ int w=nbr[b][i]; if(w==a) continue;
    for(j=0;j<deg[a];j++){ int y=nbr[a][j]; if(y==b||y==w) continue;
      int k,m;
      for(k=0;k<deg[w];k++){ int x=nbr[w][k]; if(x==a||x==b) continue;
        for(m=0;m<deg[y];m++) if(nbr[y][m]==x){ c++; break; } } } }
  return c;
}
static void add_edge(int a,int b){
  int i,x;
  addnb(a,b); addnb(b,a); ne++;
  for(i=0;i<deg[a];i++){ x=nbr[a][i]; if(x==b) continue; if(cnt[x][b]==1) V4++; cnt[x][b]++; cnt[b][x]=cnt[x][b]; }
  for(i=0;i<deg[b];i++){ x=nbr[b][i]; if(x==a) continue; if(cnt[x][a]==1) V4++; cnt[x][a]++; cnt[a][x]=cnt[x][a]; }
}
static void del_edge(int a,int b){
  int i,x;
  delnb(a,b); delnb(b,a); ne--;
  for(i=0;i<deg[a];i++){ x=nbr[a][i]; if(cnt[x][b]==2) V4--; cnt[x][b]--; cnt[b][x]=cnt[x][b]; }
  for(i=0;i<deg[b];i++){ x=nbr[b][i]; if(cnt[x][a]==2) V4--; cnt[x][a]--; cnt[a][x]=cnt[x][a]; }
}
static void savebest(void){
  FILE*f=fopen(outf,"w"); int i,j;
  for(i=0;i<N;i++) for(j=0;j<deg[i];j++) if(nbr[i][j]>i) fprintf(f,"%d %d\n",i,nbr[i][j]);
  fclose(f);
}
static void recompute(void){
  int i,j,k;
  V4=0;V5=0;
  for(i=0;i<N;i++) for(j=0;j<N;j++) cnt[i][j]=0;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){ int c=0; for(k=0;k<deg[i];k++) if(has(j,nbr[i][k])) c++; cnt[i][j]=cnt[j][i]=c; if(c>=2) V4++; }
  if(mode==0) for(i=0;i<N;i++) for(j=0;j<deg[i];j++) if(nbr[i][j]>i) V5+=count5(i,nbr[i][j]);
}
int main(int argc,char**argv){
  double tlimit; int seed;
  outf=argc>1?argv[1]:"/work/solution.txt";
  tlimit=argc>2?atof(argv[2]):20.0;
  mode=argc>3?atoi(argv[3]):0;
  cut=argc>4?atoi(argv[4]):38;
  seed=argc>5?atoi(argv[5]):1;
  rs=1234567ULL*(u64)seed+987654321ULL; for(int i=0;i<8;i++) rnd64();
  memset(deg,0,sizeof(deg)); ne=0; bestE=0;
  clock_t t0=clock();
  /* load initial from outf if exists */
  FILE*f=fopen(outf,"r");
  if(f){ int u,v; while(fscanf(f,"%d %d",&u,&v)==2){ addnb(u,v); addnb(v,u); ne++; } fclose(f); }
  recompute();
  bestE=ne; fprintf(stderr,"start %d V4 %d V5 %d\n",ne,V4,V5);
  long long moves=0;
  double T=2.0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    int a,b,dV4,dV5,de,delta;
    if(mode==1){ a=rndi(cut); b=cut+rndi(N-cut); }
    else { a=rndi(N); b=rndi(N); if(a==b) continue; }
    if(has(a,b)){
      int i,x; de=-1; dV4=0; dV5=0;
      for(i=0;i<deg[a];i++){ x=nbr[a][i]; if(x!=b&&cnt[x][b]==2) dV4--; }
      for(i=0;i<deg[b];i++){ x=nbr[b][i]; if(x!=a&&cnt[x][a]==2) dV4--; }
      if(mode==0) dV5=-count5(a,b);
    } else {
      int i,x; de=1; dV4=0; dV5=0;
      for(i=0;i<deg[a];i++){ x=nbr[a][i]; if(cnt[x][b]==1) dV4++; }
      for(i=0;i<deg[b];i++){ x=nbr[b][i]; if(cnt[x][a]==1) dV4++; }
      if(mode==0) dV5=count5(a,b);
    }
    delta=L4*dV4+L5*dV5-de;
    if(delta<=0 || rndd()<exp(-(double)delta/T)){
      moves++;
      if(de<0) del_edge(a,b); else add_edge(a,b);
      V5+=dV5;
      if(V4==0&&V5==0&&ne>bestE){ bestE=ne; savebest(); fprintf(stderr,"best %d (moves %lld)\n",ne,moves); }
    }
    T*=0.99999; if(T<0.15) T=0.15;
  }
  fprintf(stderr,"final best %d ne %d V4 %d V5 %d moves %lld\n",bestE,ne,V4,V5,moves);
  if(ne>bestE&&V4==0&&V5==0){ bestE=ne; savebest(); }
  return 0;
}

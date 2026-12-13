#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef NV
#define NV 20
#endif
#define N NV

static int L[N][N];
static unsigned long long rs;

static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static int pc(int r1,int r2){
  int d[N]; int cnt=0; int x,y;
  for(int c=0;c<N;c++) d[L[r1][c]]=L[r2][c];
  for(x=0;x<N;x++){ y=d[x]; if(y!=x && d[y]==x) cnt++; }
  return cnt>>1;
}
static long fullscore(void){ long t=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) t+=pc(i,j); return t; }

static void writeout(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",L[i][j]); } fputc('\n',f);} 
  fclose(f);
}
static void init_start(void){
  if(N%2==0){
    int m=N/2;
    for(int i=0;i<m;i++) for(int e=0;e<2;e++)
      for(int k=0;k<m;k++) for(int l=0;l<2;l++){
        int s = e? -1 : 1;
        int ii = ((i + s*k)%m+m)%m;
        L[2*i+e][2*k+l] = 2*ii+(e^l);
      }
  } else {
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
  }
}

/* bipartite k-regular graph */
static int adj[N][N];
static int matchR[N], seen[N];
static int dfs(int u){
  for(int v=0;v<N;v++) if(adj[u][v] && !seen[v]){
    seen[v]=1;
    if(matchR[v]<0 || dfs(matchR[v])){ matchR[v]=u; return 1; }
  }
  return 0;
}
/* returns number of perfect matchings found (== k), filling mset[t][i] = right partner of left i */
static int colorize(int k,int mset[][N]){
  int got=0;
  for(int t=0;t<k;t++){
    for(int v=0;v<N;v++) matchR[v]=-1;
    int ok=1;
    for(int u=0;u<N;u++){ for(int v=0;v<N;v++) seen[v]=0; if(!dfs(u)){ ok=0; break; } }
    if(!ok) return got;
    int L2[N];
    for(int v=0;v<N;v++){ int u=matchR[v]; if(u<0) return got; L2[u]=v; }
    for(int i=0;i<N;i++){ mset[t][i]=L2[i]; adj[i][L2[i]]=0; }
    got++;
  }
  return got;
}

int main(int argc,char**argv){
  if(argc<6){ fprintf(stderr,"usage: sa2 seed iters T0 T1 out [infile]\n"); return 1; }
  unsigned long long seed = strtoull(argv[1],0,10);
  long iters = atol(argv[2]);
  double T0=atof(argv[3]), T1=atof(argv[4]);
  const char*out=argv[5];
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd64();

  if(argc>=7){
    FILE*f=fopen(argv[6],"r"); if(!f){ fprintf(stderr,"cannot open\n"); return 1; }
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){ fprintf(stderr,"read err\n"); return 1; }
    fclose(f);
  } else init_start();

  long total = fullscore();
  int BEST[N][N]; memcpy(BEST,L,sizeof L); long bestscore=total;
  long start=total;
  writeout(out);

  double cool = pow(T1/T0, 1.0/(double)(iters>0?iters:1));
  double T=T0;
  int mset[8][N];
  int chosen[8];
  int chosenset[N];
  for(long it=0; it<iters; ++it){
    T *= cool;
    int orient = rndi(3);
    int k = 2 + rndi(4); /* 2..5 */
    /* choose k distinct lines */
    memset(chosenset,0,sizeof chosenset);
    int okc=1;
    for(int t=0;t<k;t++){ int v; do{ v=rndi(N);}while(chosenset[v]); chosenset[v]=1; chosen[t]=v; }
    if(!okc) continue;
    memset(adj,0,sizeof adj);
    if(orient==0){
      for(int c=0;c<N;c++){
        for(int s=0;s<N;s++){
          int avail=1;
          for(int t=0;t<k;t++){ if(L[chosen[t]][c]==s){ avail=0; break; } }
          /* symbol s is available at column c iff some removed row had it -> equivalently not used by remaining */
          if(!avail) adj[c][s]=1;
        }
      }
    } else if(orient==1){
      for(int r=0;r<N;r++)
        for(int t=0;t<k;t++) adj[r][L[r][chosen[t]]]=1;
    } else {
      for(int r=0;r<N;r++)
        for(int c=0;c<N;c++) if(chosenset[L[r][c]]) adj[r][c]=1;
    }
    static int SAVE[N][N];
    memcpy(SAVE,L,sizeof L);
    int got = colorize(k,mset);
    if(got<k) continue;
    /* random permutation of matchings to lines */
    int perm[8]; for(int t=0;t<k;t++) perm[t]=t;
    for(int t=k-1;t>0;t--){ int j=rndi(t+1); int tmp=perm[t]; perm[t]=perm[j]; perm[j]=tmp; }
    /* apply */
    if(orient==0){
      for(int t=0;t<k;t++){ int line=chosen[perm[t]]; for(int c=0;c<N;c++) L[line][c]=mset[t][c]; }
    } else if(orient==1){
      for(int t=0;t<k;t++){ int line=chosen[perm[t]]; for(int r=0;r<N;r++) L[r][line]=mset[t][r]; }
    } else {
      for(int t=0;t<k;t++){ int line=chosen[perm[t]]; for(int r=0;r<N;r++) L[r][mset[t][r]]=line; }
    }
    long nw = fullscore();
    long delta = nw-total;
    if(delta>=0 || rndd()<exp((double)delta/T)){
      total=nw;
      if(total>bestscore){ bestscore=total; memcpy(BEST,L,sizeof L); writeout(out); }
    } else {
      memcpy(L,SAVE,sizeof L);
    }
    (void)okc;
  }
  memcpy(L,BEST,sizeof L);
  fprintf(stderr,"start %ld best %ld\n",start,bestscore);
  writeout(out);
  printf("%ld\n",bestscore);
  return 0;
}

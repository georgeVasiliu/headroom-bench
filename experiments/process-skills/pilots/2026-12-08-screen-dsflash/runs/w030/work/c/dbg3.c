#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static int EU[6000], EV[6000], m;
static u64 sstate=12345;
static inline u64 rnd(void){ sstate^=sstate<<13; sstate^=sstate>>7; sstate^=sstate<<17; return sstate; }
static inline int GET(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static inline void addE(int u,int v){ adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); EU[m]=u; EV[m]=v; m++; }
static inline void delE(int idx){ int u=EU[idx],v=EV[idx]; adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63)); EU[idx]=EU[m-1]; EV[idx]=EV[m-1]; m--; }
static int feasible(int u,int v){
  if(GET(u,v)) return 0;
  for(int k=0;k<2;k++){ u64 w=adj[u][k]; while(w){ int a=k*64+__builtin_ctzll(w); w&=w-1; if(a==v) continue;
      u64 M0=adj[a][0]&adj[v][0], M1=adj[a][1]&adj[v][1];
      M0&=~(1ULL<<(u&63)); M1&=~(1ULL<<(u&63));
      if(M0||M1) return 0; } }
  for(int k=0;k<2;k++){ u64 w=adj[u][k]; while(w){ int a=k*64+__builtin_ctzll(w); w&=w-1; if(a==v) continue;
      for(int kk=0;kk<2;kk++){ u64 w2=adj[a][kk]; while(w2){ int b=kk*64+__builtin_ctzll(w2); w2&=w2-1; if(b==u||b==v) continue;
          u64 M0=adj[b][0]&adj[v][0], M1=adj[b][1]&adj[v][1];
          M0&=~(1ULL<<(u&63)); M1&=~(1ULL<<(u&63));
          M0&=~(1ULL<<(a&63)); M1&=~(1ULL<<(a&63));
          if(M0||M1) return 0; } } } }
  return 1;
}
static int pairu[3000],pairv[3000],npairs;
static void genpairs(void){ npairs=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){pairu[npairs]=i;pairv[npairs]=j;npairs++;} }
static void shufflepairs(void){ for(int i=npairs-1;i>0;i--){int j=(int)(rnd()%(u64)(i+1));int t=pairu[i];pairu[i]=pairu[j];pairu[j]=t;t=pairv[i];pairv[i]=pairv[j];pairv[j]=t;} }
static int validate2(char*tag,int pu,int pv){
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){
    int c=__builtin_popcountll(adj[u][0]&adj[v][0])+__builtin_popcountll(adj[u][1]&adj[v][1]);
    if(c>1){ fprintf(stderr,"%s: C4 pair %d %d m=%d added %d %d\n",tag,u,v,m,pu,pv);
      for(int z=0;z<N;z++){ if(GET(u,z)&&GET(v,z)) fprintf(stderr," common %d: u~?%d v~?%d  u-z=%d v-z=%d\n",z,GET(u,z),GET(v,z),GET(u,z),GET(v,z)); }
      for(int z=0;z<N;z++){ if(GET(u,z)) fprintf(stderr,"N(%d) has %d\n",u,z); }
      for(int z=0;z<N;z++){ if(GET(v,z)) fprintf(stderr,"N(%d) has %d\n",v,z); }
      return 0; }
  }
  return 1;
}
static int validate(char*tag){
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){
    int c=__builtin_popcountll(adj[u][0]&adj[v][0])+__builtin_popcountll(adj[u][1]&adj[v][1]);
    if(c>1){ fprintf(stderr,"%s: C4 pair %d %d m=%d\n",tag,u,v,m); return 0; }
  }
  return 1;
}
int main(int argc,char**argv){
  int iters=argc>1?atoi(argv[1]):100;
  genpairs();
  memset(adj,0,sizeof adj); m=0;
  int added=1;
  while(added){ added=0; shufflepairs();
    for(int i=0;i<npairs;i++){ if(feasible(pairu[i],pairv[i])){ addE(pairu[i],pairv[i]); added=1; if(!validate2("fill",pairu[i],pairv[i])) return 1; } } }
  fprintf(stderr,"initial m=%d\n",m);
  for(int it=0;it<iters;it++){
    int r=3+(int)(rnd()%6);
    for(int q=0;q<r&&m>0;q++) delE(rnd()%m);
    int added2=1;
    while(added2){ added2=0; shufflepairs();
      for(int i=0;i<npairs;i++){ if(feasible(pairu[i],pairv[i])){ addE(pairu[i],pairv[i]); added2=1; if(!validate("kickfill")) return 1; } } }
  }
  fprintf(stderr,"ok m=%d\n",m);
  return 0;
}

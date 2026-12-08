#include <stdio.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static int m;
static inline int GET(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static inline void addE(int u,int v){ adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63); m++; }
static int feasible(int u,int v){
  if(GET(u,v)) return 0;
  if((adj[u][0]&adj[v][0])||(adj[u][1]&adj[v][1])) return 0;
  return 1;
}
static u64 sstate=7;
static inline u64 rnd(void){ sstate^=sstate<<13; sstate^=sstate>>7; sstate^=sstate<<17; return sstate; }
static void shufflepairs(int*pu,int*pv,int np){ for(int i=np-1;i>0;i--){int j=(int)(rnd()%(u64)(i+1));int t=pu[i];pu[i]=pu[j];pu[j]=t;t=pv[i];pv[i]=pv[j];pv[j]=t;} }
int main(){
  int pairu[3000],pairv[3000],npairs=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ pairu[npairs]=i; pairv[npairs]=j; npairs++; }
  int added=1;
  while(added){ added=0; shufflepairs(pairu,pairv,npairs);
    for(int i=0;i<npairs;i++){
      int u=pairu[i],v=pairv[i];
      if(feasible(u,v)){ addE(u,v); added=1;
        for(int x=0;x<N;x++){ if(x==u||x==v) continue; if(GET(u,x)&&GET(v,x)){ printf("BAD %d-%d via %d m=%d\n",u,v,x,m); return 1; } }
        printf("E %d %d\n",u,v);
      }
    }
  }
  printf("ok m=%d\n",m);
  return 0;
}

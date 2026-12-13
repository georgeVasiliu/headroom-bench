#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 77
typedef unsigned long long u64;
static u64 adj[N][2];
static int deg[N];
static int EU[6000], EV[6000], m;
static u64 sstate;
static inline u64 rnd(void){ sstate^=sstate<<13; sstate^=sstate>>7; sstate^=sstate<<17; return sstate; }
static inline int GET(int u,int v){ return (int)((adj[u][v>>6]>>(v&63))&1ULL); }
static inline void addE(int u,int v){
  adj[u][v>>6]|=1ULL<<(v&63); adj[v][u>>6]|=1ULL<<(u&63);
  deg[u]++; deg[v]++;
  EU[m]=u; EV[m]=v; m++;
}
static inline void delE(int idx){
  int u=EU[idx], v=EV[idx];
  adj[u][v>>6]&=~(1ULL<<(v&63)); adj[v][u>>6]&=~(1ULL<<(u&63));
  deg[u]--; deg[v]--;
  EU[idx]=EU[m-1]; EV[idx]=EV[m-1]; m--;
}
static int feasible(int u,int v){
  int k;
  if(GET(u,v)) return 0;
  if((adj[u][0]&adj[v][0])||(adj[u][1]&adj[v][1])) return 0;
  for(k=0;k<2;k++){
    u64 w=adj[u][k];
    while(w){
      int a=k*64+__builtin_ctzll(w);
      w&=w-1;
      if(a==v) continue;
      int kk;
      for(kk=0;kk<2;kk++){
        u64 w2=adj[a][kk];
        while(w2){
          int b=kk*64+__builtin_ctzll(w2);
          w2&=w2-1;
          if(b==u) continue;
          if(b==v) continue;
          u64 M0=adj[b][0]&adj[v][0], M1=adj[b][1]&adj[v][1];
          M0&=~(1ULL<<(a&63)); M1&=~(1ULL<<(a>>6));
          M0&=~(1ULL<<(u&63)); M1&=~(1ULL<<(u>>6));
          if(M0||M1) return 0;
        }
      }
    }
  }
  return 1;
}
static int pairu[3000],pairv[3000],npairs;
static void genpairs(void){ npairs=0; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){pairu[npairs]=i;pairv[npairs]=j;npairs++;} }
static void shufflepairs(void){ for(int i=npairs-1;i>0;i--){int j=(int)(rnd()%(u64)(i+1));int t=pairu[i];pairu[i]=pairu[j];pairu[j]=t;t=pairv[i];pairv[i]=pairv[j];pairv[j]=t;} }
int checkall(void){
  for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){int c=0;for(int w=0;w<N;w++) if(GET(u,w)&&GET(v,w)) c++; if(c>1) return 0;}
  /* C5 brute force */
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){ /* path len4 from a to b? */ }
  return 1;
}
int main(int argc,char**argv){
  sstate=argc>1?(u64)atoll(argv[1]):1;
  genpairs();
  for(int trial=0;trial<50;trial++){
    memset(adj,0,sizeof(adj)); m=0;
    int added=1;
    while(added){ added=0; shufflepairs();
      for(int i=0;i<npairs;i++){ if(feasible(pairu[i],pairv[i])){ int u=pairu[i],v=pairv[i]; addE(u,v); added=1;
      for(int x=0;x<N;x++){ if(x==u||x==v) continue; if(GET(u,x)&&GET(v,x)){ printf("BAD %d-%d via %d m=%d\n",u,v,x,m); return 1; } }
      } }
      if(!checkall()){ printf("INVALID m=%d\n",m);
      for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){int c=0,ws[20];for(int w=0;w<N;w++) if(GET(u,w)&&GET(v,w)) ws[c++]=w; if(c>1){printf("C4 %d-%d via",u,v); for(int z=0;z<c;z++)printf(" %d",ws[z]); printf("  adjbits0=%llx adjbits25=%llx\n",adj[0][0],adj[25][0]);} } for(int u=0;u<N;u++)for(int v=u+1;v<N;v++){int c=0,ws[5];for(int w=0;w<N;w++) if(GET(u,w)&&GET(v,w)) ws[c++]=w; if(c>1){printf("C4 %d-%d-%d-%d-%d\n",u,ws[0],v,ws[1],u);} } return 1; }
    }
    printf("trial %d m=%d\n",trial,m);
  }
  return 0;
}

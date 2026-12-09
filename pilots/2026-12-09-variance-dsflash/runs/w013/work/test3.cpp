#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <random>
#include <chrono>
#include <cmath>
#include <algorithm>
using namespace std;

static const int N = 77;
uint64_t A[N][2];
int CN[N][N];          // common neighbour count
int m;
long long conf4, c5;

mt19937_64 rng(999);

static inline int popc(uint64_t x){ return __builtin_popcountll(x); }
static inline bool hasE(int u,int v){ return (A[u][v>>6]>>(v&63))&1ull; }
static inline void setE(int u,int v){ A[u][v>>6]|=1ull<<(v&63); A[v][u>>6]|=1ull<<(u&63); }
static inline void clrE(int u,int v){ A[u][v>>6]&=~(1ull<<(v&63)); A[v][u>>6]&=~(1ull<<(u&63)); }

long long count5(int u,int v){
  long long tot=0;
  for(int w1=0;w1<2;w1++){
    uint64_t mv=A[v][w1];
    while(mv){ int b1=__builtin_ctzll(mv); mv&=mv-1; int a=w1*64+b1; if(a==u) continue;
      for(int w2=0;w2<2;w2++){
        uint64_t mu=A[u][w2];
        while(mu){ int b2=__builtin_ctzll(mu); mu&=mu-1; int c=w2*64+b2; if(c==v||c==a) continue;
          uint64_t t0=A[a][0]&A[c][0], t1=A[a][1]&A[c][1];
          while(t0){ int b=__builtin_ctzll(t0); t0&=t0-1; if(b!=u&&b!=v) tot++; }
          while(t1){ int b=64+__builtin_ctzll(t1); t1&=t1-1; if(b!=u&&b!=v) tot++; }
        }
      }
    }
  }
  return tot;
}

void addEdge(int u,int v){
  setE(u,v); m++;
  for(int w=0;w<2;w++){ uint64_t mu=A[u][w];
    while(mu){ int b=__builtin_ctzll(mu); mu&=mu-1; int x=w*64+b; if(x==v) continue;
      if(++CN[v][x]>=2) conf4++; CN[x][v]=CN[v][x]; } }
  for(int w=0;w<2;w++){ uint64_t mv=A[v][w];
    while(mv){ int b=__builtin_ctzll(mv); mv&=mv-1; int y=w*64+b; if(y==u) continue;
      if(++CN[u][y]>=2) conf4++; CN[y][u]=CN[u][y]; } }
  c5 += count5(u,v);
}
void delEdge(int u,int v){
  clrE(u,v); m--;
  for(int w=0;w<2;w++){ uint64_t mu=A[u][w];
    while(mu){ int b=__builtin_ctzll(mu); mu&=mu-1; int x=w*64+b; if(x==v) continue;
      if(--CN[v][x]>=1) conf4--; CN[x][v]=CN[v][x]; } }
  for(int w=0;w<2;w++){ uint64_t mv=A[v][w];
    while(mv){ int b=__builtin_ctzll(mv); mv&=mv-1; int y=w*64+b; if(y==u) continue;
      if(--CN[u][y]>=1) conf4--; CN[y][u]=CN[u][y]; } }
  c5 -= count5(u,v);
}

void rebuildCN(){
  memset(CN,0,sizeof(CN)); conf4=0; c5=0; m=0;
  for(int u=0;u<N;u++) for(int v=0;v<N;v++) if(u!=v && hasE(u,v)) m++;
  m/=2;
  for(int u=0;u<N;u++){ int nb[80],k=0;
    for(int w=0;w<2;w++){ uint64_t mu=A[u][w];
      while(mu){ int b=__builtin_ctzll(mu); mu&=mu-1; nb[k++]=w*64+b; } }
    for(int i=0;i<k;i++) for(int j=i+1;j<k;j++){ CN[nb[i]][nb[j]]++; CN[nb[j]][nb[i]]++; } }
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if(CN[u][v]>1) conf4 += CN[u][v]-1;
  // count 5-cycles: sum over edges count5/2 ... careful: each C5 counted twice per edge? use total
  long long tot=0;
  for(int u=0;u<N;u++) for(int w=0;w<2;w++){ uint64_t mu=A[u][w];
    while(mu){ int b=__builtin_ctzll(mu); mu&=mu-1; int v=w*64+b; if(v<u) continue; tot+=count5(u,v); } }
  c5=tot/5;
}

vector<pair<int,int>> curE(){
  vector<pair<int,int>> r;
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if(hasE(u,v)) r.push_back({u,v});
  return r;
}

void saveGraph(const char* fn){
  FILE* f=fopen(fn,"w");
  for(int u=0;u<N;u++) for(int v=u+1;v<N;v++) if(hasE(u,v)) fprintf(f,"%d %d\n",u,v);
  fclose(f);
}


static int saved[77][77];
int main(){
  rng.seed(7);
  memset(A,0,sizeof(A)); rebuildCN();
  for(int it=0;it<2000;it++){
    int u=rng()%N,v=rng()%N; if(u==v) continue; if(u>v) swap(u,v);
    bool add=!hasE(u,v);
    int cnf0=conf4; long long c50=c5;
    if(add) addEdge(u,v); else delEdge(u,v);
    memcpy(saved,CN,sizeof saved);
    int mconf=conf4; long long mc5=c5; int mm=m;
    rebuildCN();
    bool bad=false;
    for(int a=0;a<77;a++)for(int b=0;b<77;b++) if(saved[a][b]!=CN[a][b]){ if(!bad){printf("it=%d add=%d (%d,%d): CN diff at %d %d : %d vs %d\n",it,(int)add,u,v,a,b,saved[a][b],CN[a][b]);bad=true;} }
    if(bad||mconf!=conf4||mc5!=c5||mm!=m){
      printf("  conf %d vs %d (before %d), c5 %lld vs %lld, m %d vs %d\n",mconf,conf4,cnf0,mc5,c5,mm,m);
      return 1;
    }
  }
  printf("all ok\n");
  return 0;
}

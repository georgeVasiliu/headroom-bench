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
vector<pair<int,int>> E;
mt19937 rng(12345);

static inline int popc(uint64_t x){ return __builtin_popcountll(x); }
static inline bool hasE(int u,int v){ return (A[u][v>>6]>>(v&63))&1ull; }
static inline void addE(int u,int v){
  A[u][v>>6]|=1ull<<(v&63); A[v][u>>6]|=1ull<<(u&63); E.push_back({u,v});
}
static inline void remE(int u,int v){
  A[u][v>>6]&=~(1ull<<(v&63)); A[v][u>>6]&=~(1ull<<(u&63));
}

bool canAdd(int u,int v){
  if(hasE(u,v)) return false;
  uint64_t au0=A[u][0],au1=A[u][1],av0=A[v][0],av1=A[v][1];
  if(popc(au0&av0)+popc(au1&av1) > 1) return false;
  for(int w=0;w<2;w++){
    uint64_t m=(w==0?au0:au1);
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int x=w*64+b; if(x==v) continue;
      if(popc(av0&A[x][0])+popc(av1&A[x][1])>0) return false;
    }
  }
  for(int w=0;w<2;w++){
    uint64_t m=(w==0?av0:av1);
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int y=w*64+b; if(y==u) continue;
      if(popc(au0&A[y][0])+popc(au1&A[y][1])>0) return false;
    }
  }
  for(int w1=0;w1<2;w1++){
    uint64_t mv=(w1==0?av0:av1);
    while(mv){ int b1=__builtin_ctzll(mv); mv&=mv-1; int a=w1*64+b1; if(a==u) continue;
      for(int w2=0;w2<2;w2++){
        uint64_t mu=(w2==0?au0:au1);
        while(mu){ int b2=__builtin_ctzll(mu); mu&=mu-1; int c=w2*64+b2; if(c==v||c==a) continue;
          uint64_t t0=A[a][0]&A[c][0], t1=A[a][1]&A[c][1];
          if(t0){ int bb=__builtin_ctzll(t0); if(bb!=u&&bb!=v) return false; }
          if(t1){ int bb=64+__builtin_ctzll(t1); if(bb!=u&&bb!=v) return false; }
        }
      }
    }
  }
  return true;
}

void greedyPass(vector<pair<int,int>>& pairs){
  shuffle(pairs.begin(),pairs.end(),rng);
  for(auto&p:pairs) if(canAdd(p.first,p.second)) addE(p.first,p.second);
}

void saveBest(const char* fn, const vector<pair<int,int>>& Ee){
  FILE* f=fopen(fn,"w");
  for(auto&p:Ee) fprintf(f,"%d %d\n",p.first,p.second);
  fclose(f);
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 20.0;
  unsigned seed = argc>2? (unsigned)atoi(argv[2]) : 1;
  const char* initf = argc>3? argv[3] : "";
  rng.seed(seed);
  memset(A,0,sizeof(A)); E.clear();
  if(initf[0]){
    FILE* f=fopen(initf,"r"); int a,b;
    while(fscanf(f,"%d %d",&a,&b)==2){ if(!hasE(a,b)) addE(a,b); }
    fclose(f);
  }
  vector<pair<int,int>> pairs;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) pairs.push_back({i,j});
  auto t0=chrono::steady_clock::now();
  int best=(int)E.size();
  vector<pair<int,int>> bestE=E;
  saveBest("/work/best.txt",bestE);
  fprintf(stderr,"init %d\n",best);
  long long iters=0;
  int cur=best;
  double T=0.6;
  while(true){
    double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(el>tl) break;
    iters++;
    vector<pair<int,int>> saved=E;
    // ruin
    if(rng()%2){
      int k = 1 + (int)(rng()% (unsigned)(1+cur/12));
      if(k> (int)E.size()) k=(int)E.size();
      for(int t=0;t<k;t++){
        if(E.empty()) break;
        int idx=(int)(rng()%(unsigned)E.size());
        remE(E[idx].first,E[idx].second);
        E[idx]=E.back(); E.pop_back();
      }
    } else {
      int vtx=(int)(rng()%N);
      for(int i=(int)E.size()-1;i>=0;i--) if(E[i].first==vtx||E[i].second==vtx){ remE(E[i].first,E[i].second); E[i]=E.back(); E.pop_back(); }
    }
    greedyPass(pairs);
    int nw=(int)E.size();
    bool acc=false;
    if(nw>=cur) acc=true;
    else if(exp(-(double)(cur-nw)/T) > (double)(rng()%1000000)/1000000.0) acc=true;
    if(acc){ cur=nw;
      if(nw>best){ best=nw; bestE=E; saveBest("/work/best.txt",bestE);
        fprintf(stderr,"best %d (it %lld t=%.1f)\n",best,iters,el); }
    } else { E=saved; memset(A,0,sizeof(A)); for(auto&p:E) { A[p.first][p.second>>6]|=1ull<<(p.second&63); A[p.second][p.first>>6]|=1ull<<(p.first&63);} }
  }
  fprintf(stderr,"final best %d iters %lld\n",best,iters);
  return 0;
}

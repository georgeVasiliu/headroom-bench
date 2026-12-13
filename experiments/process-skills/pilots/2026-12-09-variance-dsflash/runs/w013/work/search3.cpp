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
int CNV[N][N];       // unique common neighbour or -1
vector<pair<int,int>> E;
mt19937 rng(12345);

static inline bool hasE(int u,int v){ return (A[u][v>>6]>>(v&63))&1ull; }
static inline void setE(int u,int v){ A[u][v>>6]|=1ull<<(v&63); A[v][u>>6]|=1ull<<(u&63); }
static inline void clrE(int u,int v){ A[u][v>>6]&=~(1ull<<(v&63)); A[v][u>>6]&=~(1ull<<(u&63)); }

void addE(int u,int v){
  setE(u,v); E.push_back({u,v});
  for(int w=0;w<2;w++){ uint64_t m=A[u][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int x=w*64+b; if(x==v) continue;
      CNV[v][x]=u; CNV[x][v]=u; } }
  for(int w=0;w<2;w++){ uint64_t m=A[v][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int y=w*64+b; if(y==u) continue;
      CNV[u][y]=v; CNV[y][u]=v; } }
}
void remE(int u,int v){
  clrE(u,v);
  for(int w=0;w<2;w++){ uint64_t m=A[u][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int x=w*64+b; if(x==v) continue;
      CNV[v][x]=-1; CNV[x][v]=-1; } }
  for(int w=0;w<2;w++){ uint64_t m=A[v][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int y=w*64+b; if(y==u) continue;
      CNV[u][y]=-1; CNV[y][u]=-1; } }
}

bool canAdd(int u,int v){
  if(hasE(u,v)) return false;
  // C4: for x in N(u), pair (v,x) must have no common neighbour
  for(int w=0;w<2;w++){ uint64_t m=A[u][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int x=w*64+b; if(x==v) continue;
      if(CNV[v][x]!=-1) return false; } }
  for(int w=0;w<2;w++){ uint64_t m=A[v][w];
    while(m){ int b=__builtin_ctzll(m); m&=m-1; int y=w*64+b; if(y==u) continue;
      if(CNV[u][y]!=-1) return false; } }
  // C5
  for(int w1=0;w1<2;w1++){ uint64_t mv=A[v][w1];
    while(mv){ int b1=__builtin_ctzll(mv); mv&=mv-1; int a=w1*64+b1; if(a==u) continue;
      int *row=CNV[a];
      for(int w2=0;w2<2;w2++){ uint64_t mu=A[u][w2];
        while(mu){ int b2=__builtin_ctzll(mu); mu&=mu-1; int c=w2*64+b2; if(c==v||c==a) continue;
          int bb=row[c];
          if(bb!=-1 && bb!=u && bb!=v) return false; } } } }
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
  int sample = argc>4? atoi(argv[4]) : 0;   // 0 = full pass
  rng.seed(seed);
  memset(A,0,sizeof(A)); memset(CNV,-1,sizeof(CNV)); E.clear();
  if(initf[0]){
    FILE* f=fopen(initf,"r"); int a,b;
    while(fscanf(f,"%d %d",&a,&b)==2){ if(!hasE(a,b)) addE(a,b); }
    fclose(f);
  }
  vector<pair<int,int>> allpairs, pairs;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++) allpairs.push_back({i,j});
  auto t0=chrono::steady_clock::now();
  int best=(int)E.size();
  vector<pair<int,int>> bestE=E;
  saveBest("/work/best.txt",bestE);
  fprintf(stderr,"init %d\n",best);
  long long iters=0;
  int cur=best;
  double T=0.7;
  vector<pair<int,int>> saved;
  while(true){
    double el=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(el>tl) break;
    iters++;
    saved=E;
    int mode=rng()%3;
    if(mode==0){
      int k = 1 + (int)(rng()% (unsigned)(1+cur/10));
      if(k> (int)E.size()) k=(int)E.size();
      for(int t=0;t<k;t++){
        if(E.empty()) break;
        int idx=(int)(rng()%(unsigned)E.size());
        remE(E[idx].first,E[idx].second);
        E[idx]=E.back(); E.pop_back();
      }
    } else if(mode==1){
      int vtx=(int)(rng()%N);
      for(int i=(int)E.size()-1;i>=0;i--) if(E[i].first==vtx||E[i].second==vtx){ remE(E[i].first,E[i].second); E[i]=E.back(); E.pop_back(); }
    } else {
      // remove edges inside a small random vertex subset
      int s[4]; for(int i=0;i<4;i++) s[i]=rng()%N;
      for(int i=(int)E.size()-1;i>=0;i--){
        bool in=false;
        for(int a=0;a<4;a++) for(int b=a+1;b<4;b++) if((E[i].first==s[a]&&E[i].second==s[b])||(E[i].first==s[b]&&E[i].second==s[a])) in=true;
        if(in){ remE(E[i].first,E[i].second); E[i]=E.back(); E.pop_back(); }
      }
    }
    if(sample>0){
      pairs.clear();
      for(int i=0;i<sample;i++) pairs.push_back(allpairs[rng()%allpairs.size()]);
      for(auto&p:saved) pairs.push_back(p); // not needed but harmless
      // dedupe not needed for correctness
      shuffle(pairs.begin(),pairs.end(),rng);
      for(auto&p:pairs) if(canAdd(p.first,p.second)) addE(p.first,p.second);
      pairs.clear();
    } else {
      greedyPass(allpairs);
    }
    int nw=(int)E.size();
    bool acc=false;
    if(nw>=cur) acc=true;
    else if(exp(-(double)(cur-nw)/T) > (double)(rng()%1000000)/1000000.0) acc=true;
    if(acc){ cur=nw;
      if(nw>best){ best=nw; bestE=E; saveBest("/work/best.txt",bestE);
        fprintf(stderr,"best %d (it %lld t=%.1f)\n",best,iters,el); }
    } else {
      E=saved; memset(A,0,sizeof(A)); memset(CNV,-1,sizeof(CNV));
      // rebuild from scratch: remove all then re-add
      vector<pair<int,int>> tmp=E; E.clear();
      for(auto&p:tmp) addE(p.first,p.second);
    }
  }
  fprintf(stderr,"final best %d iters %lld\n",best,iters);
  return 0;
}

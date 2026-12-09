#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <random>
#include <algorithm>
#include <chrono>
using namespace std;
mt19937 rng(1);
int main(int argc,char**argv){
  int v = atoi(argv[1]);
  int b = 77 - v;
  int T = argc>2? atoi(argv[2]) : 0;   // cap
  int trials = argc>3? atoi(argv[3]) : 20000;
  double tl = argc>4? atof(argv[4]) : 5.0;
  auto t0=chrono::steady_clock::now();
  vector<int> bestBlocks; int bestM=0;
  static unsigned char cov[64][64];
  vector<int> order(v);
  for(int i=0;i<v;i++) order[i]=i;
  for(int tr=0; tr<trials; tr++){
    if(tr%200==0){ if(chrono::duration<double>(chrono::steady_clock::now()-t0).count()>tl) break; }
    memset(cov,0,sizeof(cov));
    int m=0; vector<int> blocks;
    for(int j=0;j<b;j++){
      shuffle(order.begin(),order.end(),rng);
      vector<int> blk; 
      int cap = T>0? T : v;
      for(int idx=0; idx<v && (int)blk.size()<cap; idx++){
        int p=order[idx];
        bool ok=true;
        for(int q: blk) if(cov[p][q]){ok=false;break;}
        if(ok) blk.push_back(p);
      }
      for(int i=0;i<(int)blk.size();i++) for(int k2=i+1;k2<(int)blk.size();k2++){ cov[blk[i]][blk[k2]]=1; cov[blk[k2]][blk[i]]=1; }
      m += blk.size();
      for(int x: blk) blocks.push_back(x);
      blocks.push_back(-1);
    }
    if(m>bestM){ bestM=m; bestBlocks=blocks; }
  }
  printf("v=%d b=%d T=%d best m=%d\n",v,b,T,bestM);
  FILE*f=fopen("/work/design.txt","w");
  int off=0;
  for(int j=0;j<b;j++){
    int i=off; while(bestBlocks[i]!=-1){ i++; }
    int k=i-off;
    for(int t=off;t<i;t++) fprintf(f,"%d %d\n", bestBlocks[t], v+j);
    off=i+1;
  }
  fclose(f);
  return 0;
}

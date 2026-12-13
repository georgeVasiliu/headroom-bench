#include <bits/stdc++.h>
using namespace std;
struct Pl {int w; array<uint16_t,4> m; vector<pair<int,int>> cells;};
int W,H,FULL; vector<Pl> ps; unordered_map<uint64_t,int> memo; long long nodes=0;
uint64_t key(int x, array<uint16_t,4> const&m){return uint64_t(x)|(uint64_t(m[0])<<6)|(uint64_t(m[1])<<22)|(uint64_t(m[2])<<38)|(uint64_t(m[3])<<54);}
int rec(int x,array<uint16_t,4>&m){
 if(m[0]==FULL){int nx=x+1;if(nx>=W)return 0;array<uint16_t,4> n={m[1],m[2],m[3],0};return rec(nx,n);}
 if(x>=W)return 0;
 auto k=key(x,m);auto it=memo.find(k);if(it!=memo.end())return it->second;
 nodes++;int y=__builtin_ctz(~m[0]&FULL);
 int best;
 m[0]|=1<<y;best=rec(x,m);m[0]^=1<<y;
 for(auto &p:ps){if(!(p.m[0]&(1<<y))||x+p.w>W)continue;bool ok=1;for(int j=0;j<p.w;j++)if(m[j]&p.m[j])ok=0;if(!ok)continue;
  for(int j=0;j<p.w;j++)m[j]|=p.m[j];int v=1+rec(x,m);for(int j=0;j<p.w;j++)m[j]^=p.m[j];best=max(best,v);
 }
 memo[k]=best;return best;
}
void output(int x,array<uint16_t,4>m,vector<vector<pair<int,int>>>&sol){
 while(x<W){
  if(m[0]==FULL){array<uint16_t,4>n={m[1],m[2],m[3],0};x++;m=n;continue;}
  int target=rec(x,m),y=__builtin_ctz(~m[0]&FULL);
  m[0]|=1<<y;int v=rec(x,m);m[0]^=1<<y;
  if(v==target){m[0]|=1<<y;continue;}
  for(auto&p:ps){if(!(p.m[0]&(1<<y))||x+p.w>W)continue;bool ok=1;for(int j=0;j<p.w;j++)if(m[j]&p.m[j])ok=0;if(!ok)continue;
   for(int j=0;j<p.w;j++)m[j]|=p.m[j];v=1+rec(x,m);for(int j=0;j<p.w;j++)m[j]^=p.m[j];
   if(v==target){sol.push_back({});int n=sol.size()-1;for(auto [a,b]:p.cells)sol[n].push_back({x+a,b});for(int j=0;j<p.w;j++)m[j]|=p.m[j];goto next;}
  }
  cerr<<"recon fail\n";exit(1);next:;
 }
}
int main(int argc,char**argv){W=atoi(argv[1]);H=atoi(argv[2]);FULL=(1<<H)-1;
 vector<pair<int,int>> base={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};set<vector<pair<int,int>>> ss;auto c=base;
 for(int z=0;z<4;z++){for(auto &q:c){auto [x,y]=q;q={y,-x};}for(int refl=0;refl<2;refl++){vector<pair<int,int>> d;for(auto[x,y]:c)d.push_back({refl?-x:x,y});int mx=99,my=99;for(auto[x,y]:d){mx=min(mx,x);my=min(my,y);}for(auto&q:d){q.first-=mx;q.second-=my;}sort(d.begin(),d.end());ss.insert(d);}}
 for(auto s:ss){int w=0,h=0;for(auto[x,y]:s){w=max(w,x+1);h=max(h,y+1);}if(h>H)continue;for(int yy=0;yy+h<=H;yy++){Pl p;p.w=w;p.m={};p.cells.clear();for(auto[x,y]:s){p.m[x]|=1<<(y+yy);p.cells.push_back({x,y+yy});}ps.push_back(p);}}
 cerr<<"placements "<<ps.size()<<"\n";array<uint16_t,4>m={};int ans=rec(0,m);cerr<<"ans "<<ans<<" nodes "<<nodes<<" memo "<<memo.size()<<"\n";vector<vector<pair<int,int>>>sol;output(0,m,sol);for(auto&p:sol){for(auto[x,y]:p)cout<<x<<' '<<y<<' ';cout<<'\n';}
}

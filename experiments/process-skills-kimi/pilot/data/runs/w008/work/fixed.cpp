#include <bits/stdc++.h>
using namespace std;
struct G{int b,s,d,L,mask;};
struct Move{int s,d,L,mask,key;};
uint64_t rs=88172645463325252ULL;
inline uint64_t rr(){rs^=rs<<7;rs^=rs>>9;return rs;}
inline int rnd(int n){return rr()%n;}
int nb[72][4]; vector<G> bestg;int bestscore=194;long long nodes;
int glen(const vector<G>&g){int s=0;for(auto&a:g)s+=a.L;return s;}
void save(const vector<G>&g){ofstream f("/work/solution.txt");for(auto&a:g)for(int k=0;k<a.L;k++){int x=(a.s+a.d*k)%7;if(x<0)x+=7;f<<x<<' '<<a.b/9<<' '<<a.b%9<<'\n';}}
void consider(const vector<G>&g){int n=glen(g);if(n>bestscore){bestscore=n;bestg=g;save(g);cerr<<"BEST "<<n<<" groups "<<g.size()<<" nodes "<<nodes<<"\n";}}
vector<int> seq;double alpha;long long cap;bool stopped;
void dfs(vector<G>&g){
 if(++nodes>cap){stopped=true;return;}
 consider(g);int dep=g.size();if(dep==(int)seq.size())return;
 int b=seq[dep],conf=0;
 for(auto&old:g)for(int q=0;q<4;q++)if(nb[b][q]==old.b && (int)g.size()-1>=0 && &old!=&g.back()){conf|=old.mask;break;}
 int e=(g.back().s+g.back().d*(g.back().L-1))%7;if(e<0)e+=7;
 vector<Move> ms;
 for(int di=0;di<2;di++){int d=di?1:-1,mask=0;for(int L=1;L<=6;L++){
   int x=(e+d*(L-1))%7;if(x<0)x+=7;mask|=1<<x;
   if((mask&g.back().mask)!=(1<<e) || (mask&conf))continue;
   int key=(int)(alpha*L*100)+rnd(300);
   ms.push_back({e,d,L,mask,key});
 }}
 sort(ms.begin(),ms.end(),[](auto&a,auto&b){return a.key>b.key;});
 for(auto&m:ms){g.push_back({b,m.s,m.d,m.L,m.mask});dfs(g);g.pop_back();if(stopped)return;}
}
int main(int argc,char**argv){double limit=argc>1?atof(argv[1]):20;if(argc>2)rs=strtoull(argv[2],0,10);
 for(int y=0;y<8;y++)for(int z=0;z<9;z++){int b=y*9+z;nb[b][0]=((y+1)%8)*9+z;nb[b][1]=((y+7)%8)*9+z;nb[b][2]=y*9+(z+1)%9;nb[b][3]=y*9+(z+8)%9;}
 // row-snake Hamiltonian sequence of the base torus
 for(int y=0;y<8;y++){if(y%2==0)for(int z=0;z<9;z++)seq.push_back(y*9+z);else for(int z=8;z>=0;z--)seq.push_back(y*9+z);}
 auto t0=chrono::steady_clock::now();int restart=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<limit){
   restart++;nodes=0;cap=2000+rnd(30000);stopped=false;alpha=.2+(rr()>>11)*(1.0/9007199254740992.0)*2.5;
   vector<G> g;
   // random first arc
   int b=seq[0],s=rnd(7),d=rnd(2)?1:-1,L=1+rnd(6),mask=0;for(int k=0;k<L;k++){int x=(s+d*k)%7;if(x<0)x+=7;mask|=1<<x;}
   g.push_back({b,s,d,L,mask});dfs(g);
 }
 cerr<<"done best "<<bestscore<<" restarts "<<restart<<"\n";if(!bestg.empty())save(bestg);
}

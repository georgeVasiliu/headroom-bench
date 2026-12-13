#include <bits/stdc++.h>
using namespace std;
#ifndef FIBER
#define FIBER 2
#endif
struct G{int b,s,d,L,mask;};struct Move{int s,d,L,mask,key;};
uint64_t rs=88172645463325252ULL;inline uint64_t rr(){rs^=rs<<7;rs^=rs>>9;return rs;}inline int rnd(int n){return rr()%n;}
int dims[3]={7,8,9},ax[2],N,D1,D2,NB,nb[56][4];vector<G>bestg;int bestscore=0;long long nodes,cap,complete;bool stopped;double alpha;vector<int>seq;string outpath;
int glen(const vector<G>&g){int s=0;for(auto&a:g)s+=a.L;return s;}
void save(const vector<G>&g){ofstream f(outpath);for(auto&a:g)for(int k=0;k<a.L;k++){int q=(a.s+a.d*k)%N;if(q<0)q+=N;int c[3];c[FIBER]=q;c[ax[0]]=a.b/D2;c[ax[1]]=a.b%D2;f<<c[0]<<' '<<c[1]<<' '<<c[2]<<'\n';}}
void consider(const vector<G>&g){int n=glen(g);if(n>bestscore){bestscore=n;bestg=g;save(g);cerr<<"BEST "<<n<<" groups "<<g.size()<<" nodes "<<nodes<<"\n";}}
void dfs(vector<G>&g){if(++nodes>cap){stopped=true;return;}consider(g);int dep=g.size();if(dep==NB){complete++;return;}int b=seq[dep],conf=0;for(int i=0;i+1<(int)g.size();i++)for(int q=0;q<4;q++)if(nb[b][q]==g[i].b){conf|=g[i].mask;break;}int e=(g.back().s+g.back().d*(g.back().L-1))%N;if(e<0)e+=N;vector<Move>ms;
 for(int di=0;di<2;di++){int d=di?1:-1,mask=0;for(int L=1;L<N;L++){int x=(e+d*(L-1))%N;if(x<0)x+=N;mask|=1<<x;if((mask&g.back().mask)!=(1<<e)||(mask&conf))continue;int key=(int)(alpha*L*100)+rnd(300);ms.push_back({e,d,L,mask,key});}}
 sort(ms.begin(),ms.end(),[](auto&a,auto&b){return a.key>b.key;});for(auto&m:ms){g.push_back({b,m.s,m.d,m.L,m.mask});dfs(g);g.pop_back();if(stopped)return;}}
int main(int argc,char**argv){double limit=argc>1?atof(argv[1]):20;if(argc>2)rs=strtoull(argv[2],0,10);outpath=argc>3?argv[3]:"/work/fixedaxis.txt";int ai=0;for(int k=0;k<3;k++)if(k!=FIBER)ax[ai++]=k;N=dims[FIBER];D1=dims[ax[0]];D2=dims[ax[1]];NB=D1*D2;
 for(int u=0;u<D1;u++)for(int v=0;v<D2;v++){int b=u*D2+v;nb[b][0]=((u+1)%D1)*D2+v;nb[b][1]=((u+D1-1)%D1)*D2+v;nb[b][2]=u*D2+(v+1)%D2;nb[b][3]=u*D2+(v+D2-1)%D2;}
 for(int u=0;u<D1;u++){if(u%2==0)for(int v=0;v<D2;v++)seq.push_back(u*D2+v);else for(int v=D2-1;v>=0;v--)seq.push_back(u*D2+v);}
 auto t0=chrono::steady_clock::now();int restart=0;while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<limit){restart++;nodes=0;cap=2000+rnd(30000);stopped=false;alpha=.2+(rr()>>11)*(1.0/9007199254740992.0)*2.5;vector<G>g;int b=seq[0],s=rnd(N),d=rnd(2)?1:-1,L=1+rnd(N-1),mask=0;for(int k=0;k<L;k++){int x=(s+d*k)%N;if(x<0)x+=N;mask|=1<<x;}g.push_back({b,s,d,L,mask});dfs(g);}cerr<<"done "<<bestscore<<" restarts "<<restart<<" complete "<<complete<<"\n";save(bestg);
}

#include <bits/stdc++.h>
using namespace std;
#ifndef FIBER
#define FIBER 2
#endif
struct Group { int b, start, dir, len, mask; };
int dims[3]={7,8,9}, ax[2],N,D1,D2,NB;
int neighB[80][4];
uint64_t rngstate=0x9e3779b97f4a7c15ULL;
inline uint64_t rng64(){uint64_t x=rngstate;x^=x>>12;x^=x<<25;x^=x>>27;rngstate=x;return x*2685821657736338717ULL;}
inline int rnd(int n){return (int)(rng64()%n);}
inline double urand(){return (rng64()>>11)*(1.0/9007199254740992.0);}
vector<Group> bestg;int bestscore=0;string outpath;
void saveg(const vector<Group>& g){ofstream f(outpath);for(auto &a:g)for(int k=0;k<a.len;k++){int q=(a.start+a.dir*k)%N;if(q<0)q+=N;int c[3];c[FIBER]=q;c[ax[0]]=a.b/D2;c[ax[1]]=a.b%D2;f<<c[0]<<' '<<c[1]<<' '<<c[2]<<'\n';}}
int glen(const vector<Group>&g){int s=0;for(auto&a:g)s+=a.len;return s;}
void consider(const vector<Group>&g){int s=glen(g);if(s>bestscore){bestscore=s;bestg=g;saveg(g);cerr<<"BEST "<<bestscore<<" groups "<<g.size()<<"\n";}}
struct Move{int b,start,dir,len,mask,score;};
int main(int argc,char**argv){double timelimit=argc>1?atof(argv[1]):20;if(argc>2)rngstate=strtoull(argv[2],0,10);outpath=argc>3?argv[3]:"/work/axis.txt";
 int ai=0;for(int k=0;k<3;k++)if(k!=FIBER)ax[ai++]=k;N=dims[FIBER];D1=dims[ax[0]];D2=dims[ax[1]];NB=D1*D2;
 for(int u=0;u<D1;u++)for(int v=0;v<D2;v++){int b=u*D2+v;neighB[b][0]=((u+1)%D1)*D2+v;neighB[b][1]=((u+D1-1)%D1)*D2+v;neighB[b][2]=u*D2+(v+1)%D2;neighB[b][3]=u*D2+(v+D2-1)%D2;}
 // Load an incumbent in the same fiber representation.
 {ifstream f("/work/solution.txt");vector<array<int,3>> p;array<int,3>a;while(f>>a[0]>>a[1]>>a[2])p.push_back(a);vector<Group>cur;bool ok=!p.empty();for(int i=0;i<(int)p.size()&&ok;){int b=p[i][ax[0]]*D2+p[i][ax[1]],j=i+1;while(j<(int)p.size()&&p[j][ax[0]]*D2+p[j][ax[1]]==b)j++;int L=j-i;if(L>=N){ok=false;break;}int d=1;if(L>1){int dq=p[i+1][FIBER]-p[i][FIBER];if(dq==1||dq==-(N-1))d=1;else if(dq==-1||dq==N-1)d=-1;else ok=false;}int mask=0;for(int k=i;k<j;k++)mask|=1<<p[k][FIBER];cur.push_back({b,p[i][FIBER],d,L,mask});i=j;}if(ok){bestg=cur;bestscore=glen(cur);cerr<<"Loaded "<<bestscore<<" groups "<<cur.size()<<"\n";}}
 auto t0=chrono::steady_clock::now();long long iter=0;vector<Group>g;bool used[80];
 while(true){if((iter&255)==0&&chrono::duration<double>(chrono::steady_clock::now()-t0).count()>timelimit)break;iter++;g.clear();memset(used,0,sizeof(used));
  int mode=rnd(100);
  if(!bestg.empty()&&mode<65){g=bestg;if(rnd(2)){reverse(g.begin(),g.end());for(auto&q:g){q.start=(q.start+q.dir*(q.len-1))%N;if(q.start<0)q.start+=N;q.dir=-q.dir;}}
   int keep;if(mode<15)keep=rnd((int)g.size()+1);else{keep=(int)g.size()-1-rnd(min((int)g.size(),12));if(keep<0)keep=0;}g.resize(keep);for(auto&q:g)used[q.b]=1;
  }
  if(g.empty()){int b=rnd(NB),st=rnd(N),d=rnd(2)?1:-1,L=1+rnd(N-1),mask=0;for(int k=0;k<L;k++){int x=(st+d*k)%N;if(x<0)x+=N;mask|=1<<x;}g.push_back({b,st,d,L,mask});used[b]=1;}
  double alpha=.35+urand()*1.8,degreew=urand()*1.5;
  while(true){Group&a=g.back();int e=(a.start+a.dir*(a.len-1))%N;if(e<0)e+=N;vector<Move>moves;
   for(int ni=0;ni<4;ni++){int b=neighB[a.b][ni];if(used[b])continue;int conflict=0;for(auto&old:g)if(old.b!=a.b)for(int q=0;q<4;q++)if(neighB[b][q]==old.b){conflict|=old.mask;break;}
    for(int di=0;di<2;di++){int d=di?1:-1,mask=0;for(int L=1;L<N;L++){int x=(e+d*(L-1))%N;if(x<0)x+=N;mask|=1<<x;if((mask&a.mask)!=(1<<e)||(mask&conflict))continue;int deg=0;for(int q=0;q<4;q++)if(!used[neighB[b][q]])deg++;int sc=(int)(alpha*L*16)+degreew*deg*8+rnd(32);if(deg==0&&L<4)sc-=40;moves.push_back({b,e,d,L,mask,sc});}}
   }
   if(moves.empty())break;sort(moves.begin(),moves.end(),[](const Move&a,const Move&b){return a.score>b.score;});int top=min((int)moves.size(),1+rnd(min(4,(int)moves.size())));Move m=moves[rnd(top)];g.push_back({m.b,m.start,m.dir,m.len,m.mask});used[m.b]=1;consider(g);if(g.size()==NB)break;
  }consider(g);
 }
 cerr<<"Done "<<iter<<" best "<<bestscore<<"\n";saveg(bestg);
}

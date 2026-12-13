#include <bits/stdc++.h>
using namespace std;
struct RNG{uint64_t s;RNG(uint64_t x):s(x){} uint64_t next(){uint64_t x=s;x^=x<<7;x^=x>>9;x^=x<<8;return s=x;}int operator()(int n){return next()%n;}double d(){return (next()>>11)*(1.0/9007199254740992.0);}};
vector<array<int,7>> ps;vector<array<int,7>> cur;vector<int> owner,selected;vector<vector<int>> atcell;int score=0,bestscore=0;vector<array<int,7>> best;
void writebest(string path){ofstream f(path);for(auto&p:best){for(int z:p){f<<z%47<<' '<<z/47<<' ';}f<<'\n';}}
void removepiece(int j){selected[j]=0;for(int c:ps[j]){if(owner[c]==j)owner[c]=-1;else {cerr<<"ownererr\n";exit(2);}}score--;}
void addpiece(int j){selected[j]=1;for(int c:ps[j])owner[c]=j;score++;}
int main(int argc,char**argv){double secs=argc>1?atof(argv[1]):20;RNG rng(argc>2?stoull(argv[2]):12345);string in=argc>3?argv[3]:"/work/solution.txt";string out=argc>4?argv[4]:"/work/ls_best.txt";
 vector<pair<int,int>> base={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};set<vector<pair<int,int>>> ss;auto c=base;
 for(int z=0;z<4;z++){for(auto&q:c){auto[x,y]=q;q={y,-x};}for(int refl=0;refl<2;refl++){vector<pair<int,int>>d;for(auto[x,y]:c)d.push_back({refl?-x:x,y});int mx=99,my=99;for(auto[x,y]:d){mx=min(mx,x);my=min(my,y);}for(auto&q:d){q.first-=mx;q.second-=my;}sort(d.begin(),d.end());ss.insert(d);}}
 for(auto s:ss){int w=0,h=0;for(auto[x,y]:s){w=max(w,x+1);h=max(h,y+1);}for(int y=0;y+h<=47;y++)for(int x=0;x+w<=47;x++){array<int,7>p;int i=0;for(auto[a,b]:s)p[i++]= (y+b)*47+x+a;sort(p.begin(),p.end());ps.push_back(p);}}
 map<array<int,7>,int> ids;for(int i=0;i<ps.size();i++)ids[ps[i]]=i; owner.assign(2209,-1);selected.assign(ps.size(),0);ifstream f(in);string line;while(getline(f,line)){stringstream q(line);int x,y;array<int,7>p;for(int i=0;i<7;i++){q>>x>>y;p[i]=y*47+x;}sort(p.begin(),p.end());int j=ids[p];addpiece(j);}bestscore=score;best=cur;for(int j=0;j<ps.size();j++)if(selected[j])best.push_back(ps[j]);writebest(out);cerr<<"initial "<<score<<" placements "<<ps.size()<<"\n";
 auto start=chrono::steady_clock::now();long long it=0,last=0;int since=0;double p2=0,p3=0;
 while(true){if((it&65535)==0){double t=chrono::duration<double>(chrono::steady_clock::now()-start).count();if(t>secs)break;if(t-last>2){cerr<<"t "<<t<<" it "<<it<<" score "<<score<<" best "<<bestscore<<"\n";last=t;}}
  it++;int j=rng(ps.size());if(selected[j])continue;int con[7],nc=0;for(int z:ps[j])if(owner[z]>=0){int k=owner[z];bool seen=0;for(int a=0;a<nc;a++)if(con[a]==k)seen=1;if(!seen)con[nc++]=k;}
  bool take=nc==0||nc==1||(nc==2&&rng.d()<p2)||(nc==3&&rng.d()<p3);if(!take)continue;
  for(int a=0;a<nc;a++)removepiece(con[a]);addpiece(j);
  if(score>bestscore){bestscore=score;best.clear();for(int k=0;k<ps.size();k++)if(selected[k])best.push_back(ps[k]);writebest(out);since=0;}
  since++;if(since>2000000){ // restart from best
   for(int k=0;k<ps.size();k++)if(selected[k])removepiece(k);for(auto&p:best){int k=ids[p];addpiece(k);}since=0;
  }
 }
 cerr<<"final score "<<score<<" best "<<bestscore<<" iterations "<<it<<"\n";
}

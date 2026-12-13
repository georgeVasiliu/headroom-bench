#include <bits/stdc++.h>
using namespace std;struct R{uint64_t s;uint64_t n(){s^=s<<7;s^=s>>9;return s^=s<<8;}int operator()(int m){return n()%m;}}rng{123};
vector<array<int,7>>ps;map<array<int,7>,int>ids;vector<int>ownr,sel;vector<int>freec,lps,chosen,ans;vector<vector<int>>by;int nodes,limit;bool success;
bool dfs(int need){if(!need)return true;if(++nodes>limit)return false;int avail=0,bestc=-1;vector<int>*bestlist=0;int bestn=1e9;static vector<int> opts;vector<int> bestopts;
 for(int c:freec)if(ownr[c]==-2)avail++;
 // second pass with options
 for(int c:freec)if(ownr[c]==-2){opts.clear();for(int j:by[c]){auto&p=ps[lps[j]];bool ok=1;for(int z:p)if(ownr[z]!=-2){ok=0;break;}if(ok)opts.push_back(j);}int n=opts.size();if(n<bestn){bestn=n;bestc=c;bestopts=opts;if(n<=1)break;}}
 if(avail<need*7)return false;if(bestc<0)return false;if(bestn==0){ownr[bestc]=-3;if(dfs(need)){return true;}ownr[bestc]=-2;return false;}
 // randomized order
 for(int i=bestopts.size()-1;i>0;i--)swap(bestopts[i],bestopts[rng(i+1)]);
 for(int j:bestopts){auto&p=ps[lps[j]];for(int z:p)ownr[z]=-4;chosen.push_back(lps[j]);if(dfs(need-1))return true;chosen.pop_back();for(int z:p)ownr[z]=-2;if(nodes>limit)return false;}
 ownr[bestc]=-3;if(dfs(need))return true;ownr[bestc]=-2;return false;
}
void save(string out){ofstream f(out);for(int j=0;j<ps.size();j++)if(sel[j]){for(int c:ps[j])f<<c%47<<' '<<c/47<<' ';f<<'\n';}}
int main(int argc,char**argv){string in=argv[1],out=argv[2];double secs=atof(argv[3]);vector<pair<int,int>>base={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};set<vector<pair<int,int>>>ss;auto c=base;for(int z=0;z<4;z++){for(auto&q:c){auto[x,y]=q;q={y,-x};}for(int r=0;r<2;r++){vector<pair<int,int>>d;for(auto[x,y]:c)d.push_back({r?-x:x,y});int mx=99,my=99;for(auto[x,y]:d){mx=min(mx,x);my=min(my,y);}for(auto&q:d){q.first-=mx;q.second-=my;}sort(d.begin(),d.end());ss.insert(d);}}for(auto s:ss){int w=0,h=0;for(auto[x,y]:s){w=max(w,x+1);h=max(h,y+1);}for(int y=0;y+h<=47;y++)for(int x=0;x+w<=47;x++){array<int,7>p;int i=0;for(auto[a,b]:s)p[i++]=(y+b)*47+x+a;sort(p.begin(),p.end());ids[p]=ps.size();ps.push_back(p);}}ownr.assign(2209,-1);sel.assign(ps.size(),0);ifstream f(in);string line;int score=0;while(getline(f,line)){stringstream q(line);int x,y;array<int,7>p;for(int i=0;i<7;i++){q>>x>>y;p[i]=y*47+x;}sort(p.begin(),p.end());int j=ids[p];sel[j]=1;for(int z:p)ownr[z]=j;score++;}cerr<<"start "<<score<<"\n";auto start=chrono::steady_clock::now();int iter=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){iter++;int w=6+rng(7),h=6+rng(7),x0=rng(48-w),y0=rng(48-h);vector<int>rem;for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int j=ownr[y*47+x];if(j>=0&&sel[j]){sel[j]=0;rem.push_back(j);for(int z:ps[j])ownr[z]=-1;}}
  if(rem.size()<2){for(int j:rem){sel[j]=1;for(int z:ps[j])ownr[z]=j;}continue;}
  freec.clear();for(int c=0;c<2209;c++)if(ownr[c]<0)freec.push_back(c);lps.clear();for(int j=0;j<ps.size();j++){bool ok=1,touch=0;for(int z:ps[j]){if(ownr[z]>=0){ok=0;break;}if(z%47>=x0&&z%47<x0+w&&z/47>=y0&&z/47<y0+h)touch=1;}if(ok&&touch)lps.push_back(j);}by.assign(2209,{});for(int j=0;j<lps.size();j++)for(int z:ps[lps[j]])by[z].push_back(j);
  for(int c:freec)ownr[c]=-2;nodes=0;limit=3000;chosen.clear();success=dfs(rem.size()+1);if(success){ans=chosen;for(int j:rem){}for(int c:freec)if(ownr[c]<0)ownr[c]=-1;for(int j:ans){sel[j]=1;for(int z:ps[j])ownr[z]=j;}score++;cerr<<"IMPROVE "<<score<<" iter "<<iter<<" rem "<<rem.size()<<" free "<<freec.size()<<" nodes "<<nodes<<"\n";save(out);}else{for(int c:freec)ownr[c]=-1;for(int j:rem){sel[j]=1;for(int z:ps[j])ownr[z]=j;}}
  if(iter%100==0)cerr<<"iter "<<iter<<" score "<<score<<"\n";
 }
 save(out);cerr<<"final "<<score<<" iter "<<iter<<"\n";
}

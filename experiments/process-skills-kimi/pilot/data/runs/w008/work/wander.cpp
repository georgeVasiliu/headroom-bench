#include <bits/stdc++.h>
using namespace std;int dims[3]={7,8,9};vector<array<int,3>>P,bestP;vector<int>nei[504];int id(array<int,3>a){return(a[0]*8+a[1])*9+a[2];}array<int,3>co(int v){return{v/72,(v/9)%8,v%9};}
uint64_t rs=123456789;inline uint64_t rr(){rs^=rs<<7;rs^=rs>>9;return rs;}inline int rnd(int n){return rr()%n;}
bool outside[504],seen[504];vector<int>connector;int A,B,L;bool found;long long nodes,nodelimit;
bool dfs(int v,int depth){if(++nodes>nodelimit)return false;if(depth==L){if(v==B){found=true;return true;}return false;}int start=rnd(6),step=rnd(2)?1:5;
 for(int jj=0;jj<6;jj++){int u=nei[v][(start+jj*step)%6];if(depth==L-1){if(u==B){connector.push_back(u);if(dfs(u,L))return true;connector.pop_back();}continue;}if(outside[u]||seen[u])continue;bool ok=true;for(int w:nei[u]){if(outside[w]){if(!((w==A&&depth+1==1)||(w==B&&depth+1==L-1))){ok=false;break;}}else if(seen[w]&&w!=v){ok=false;break;}}if(!ok)continue;seen[u]=1;connector.push_back(u);if(dfs(u,depth+1))return true;connector.pop_back();seen[u]=0;}
 return false;}
bool attempt(int r,int i,int gain){memset(outside,0,sizeof(outside));for(int k=0;k<(int)P.size();k++)if(k<i||k>=i+r)outside[id(P[k])]=1;A=id(P[i-1]);B=id(P[i+r]);L=r+1+gain;connector.clear();connector.push_back(A);memset(seen,0,sizeof(seen));seen[A]=seen[B]=1;found=false;nodes=0;nodelimit=20000;if(!dfs(A,0))return false;vector<array<int,3>>Q;for(int k=0;k<i;k++)Q.push_back(P[k]);for(int k=1;k<L;k++)Q.push_back(co(connector[k]));for(int k=i+r;k<(int)P.size();k++)Q.push_back(P[k]);if(Q==P)return false;P.swap(Q);return true;}
void savebest(){ofstream f("/work/wander.txt");for(auto&a:bestP)f<<a[0]<<' '<<a[1]<<' '<<a[2]<<'\n';}
int main(int argc,char**argv){double limit=argc>1?atof(argv[1]):20;if(argc>2)rs=strtoull(argv[2],0,10);ifstream f("/work/solution.txt");array<int,3>a;while(f>>a[0]>>a[1]>>a[2])P.push_back(a);bestP=P;for(int v=0;v<504;v++){auto c=co(v);for(int k=0;k<3;k++)for(int d:{-1,1}){auto b=c;b[k]=(b[k]+d+dims[k])%dims[k];nei[v].push_back(id(b));}}
 auto t0=chrono::steady_clock::now();long long it=0,succ=0;while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<limit){it++;int q=rnd(100),gain=q<40?2:(q<50?4:0);int r=1+rnd(gain?6:9);if((int)P.size()<r+2)continue;int i=1+rnd((int)P.size()-r-1);if(attempt(r,i,gain)){succ++;if(P.size()>bestP.size()){bestP=P;savebest();cerr<<"BEST "<<bestP.size()<<" iter "<<it<<" gain "<<gain<<" r "<<r<<"\n";}if(gain==0&&rnd(1000)==0)P=bestP;}}
 savebest();cerr<<"done "<<bestP.size()<<" iterations "<<it<<" success "<<succ<<"\n";
}

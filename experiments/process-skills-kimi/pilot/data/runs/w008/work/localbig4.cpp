#include <bits/stdc++.h>
using namespace std;int dims[3]={7,8,9};vector<array<int,3>> P;vector<int> nei[504];int id(array<int,3>a){return (a[0]*8+a[1])*9+a[2];}array<int,3> co(int v){return {v/72,(v/9)%8,v%9};}
bool outside[504],seen[504];vector<int> connector;int A,B,L;bool found;long long nodes,nodelimit;
bool dfs(int v,int depth){if(++nodes>nodelimit)return false;
 if(depth==L){if(v==B){found=true;return true;}return false;}
 if(depth==0){for(int u:nei[v])if(!outside[u]&&!seen[u]){bool ok=true;for(int w:nei[u])if(outside[w]&&w!=A){ok=false;break;}if(!ok)continue;seen[u]=1;connector.push_back(u);if(dfs(u,1))return true;connector.pop_back();seen[u]=0;}return false;}
 for(int u:nei[v]){
  if(depth==L-1){if(u==B){connector.push_back(u);if(dfs(u,L))return true;connector.pop_back();}continue;}
  if(outside[u]||seen[u])continue;bool ok=true;
  for(int w:nei[u]){
   if(outside[w]){if(!((w==A&&depth+1==1)||(w==B&&depth+1==L-1))){ok=false;break;}}
   else if(seen[w]&&w!=v){ok=false;break;}
  }
  if(!ok)continue;seen[u]=1;connector.push_back(u);if(dfs(u,depth+1))return true;connector.pop_back();seen[u]=0;
 }
 return false;
}
void save(){ofstream f("/work/localbig4.txt");for(auto&a:P)f<<a[0]<<' '<<a[1]<<' '<<a[2]<<'\n';}
int main(){ifstream f("/work/solution.txt");array<int,3>a;while(f>>a[0]>>a[1]>>a[2])P.push_back(a);for(int v=0;v<504;v++){auto c=co(v);for(int k=0;k<3;k++)for(int d:{-1,1}){auto b=c;b[k]=(b[k]+d+dims[k])%dims[k];nei[v].push_back(id(b));}}
 cerr<<"start "<<P.size()<<"\n";bool improved=true;int rounds=0;
 while(improved&&rounds++<30){improved=false;
  for(int r=1;r<=12&&!improved;r++)for(int i=0;i+r<(int)P.size()&&!improved;i++){
   // r old internal vertices i..i+r-1; boundaries i-1 and i+r
   if(i==0||i+r>=(int)P.size())continue;memset(outside,0,sizeof(outside));for(int k=0;k<(int)P.size();k++)if(k<i||k>=i+r)outside[id(P[k])]=1;
   A=id(P[i-1]);B=id(P[i+r]);L=r+5;nodes=0;nodelimit=300000;connector.clear();connector.push_back(A);memset(seen,0,sizeof(seen));seen[A]=seen[B]=1;found=false;
   if(dfs(A,0)){
    vector<array<int,3>> Q;for(int k=0;k<i;k++)Q.push_back(P[k]);for(int k=1;k<L;k++)Q.push_back(co(connector[k]));for(int k=i+r;k<(int)P.size();k++)Q.push_back(P[k]);P.swap(Q);improved=true;cerr<<"improved "<<P.size()<<" r "<<r<<" i "<<i<<"\n";save();
   }
  }
 }
 save();cerr<<"final "<<P.size()<<"\n";
}

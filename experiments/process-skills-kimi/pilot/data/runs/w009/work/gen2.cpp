#include <bits/stdc++.h>
using namespace std; const int N=650;
vector<int> dv[N+1];
int gen(const vector<int>& tie, vector<int>&out, double perturb=0, mt19937 *rng=nullptr){int S[N+1]={};int E=0;out.resize(N);for(int i=1;i<=N;i++){int h=0;for(int d:dv[i])h+=S[d];int v;if(h)v=h>0?-1:1;else v=tie[(i-1)%tie.size()];if(perturb && (rng&&uniform_real_distribution<double>(0,1)(*rng)<perturb))v=-v;out[i-1]=v;for(int d:dv[i]){S[d]+=v;E+=S[d]*S[d];}}return E;}
void save(vector<int>&x,const char*fn){ofstream f(fn);for(int v:x)f<<(v>0?'+':'-');f<<'\n';}
int main(int argc,char**argv){for(int i=1;i<=N;i++)for(int d=1;d<=i;d++)if(i%d==0)dv[i].push_back(d);double secs=argc>1?atof(argv[1]):10;mt19937 rng(argc>2?atoi(argv[2]):1);vector<int>x,bx;int best=5835;auto st=chrono::steady_clock::now();long long it=0;
// all periods through 16
for(int k=17;k<=20;k++){int M=1<<k;vector<int>t(k);for(int mask=0;mask<M;mask++){for(int j=0;j<k;j++)t[j]=(mask>>j&1)?1:-1;int e=gen(t,x);if(e<best){best=e;bx=x;cerr<<"best "<<best<<" period "<<k<<" mask "<<mask<<"\n";save(bx,"/work/genbest2.txt");}}}
vector<int>t(N);while(chrono::duration<double>(chrono::steady_clock::now()-st).count()<secs){it++;double p=0;if(it%4==0)p=0.002;else if(it%4==1)p=0.005;else if(it%4==2)p=0.01;for(int&i:t)i=(rng()&1)?1:-1;int e=gen(t,x,p,&rng);if(e<best){best=e;bx=x;cerr<<"best "<<best<<" iter "<<it<<" p "<<p<<"\n";save(bx,"/work/genbest2.txt");}}
cerr<<"iters "<<it<<" best "<<best<<"\n";
}

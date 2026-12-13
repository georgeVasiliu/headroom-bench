#include <bits/stdc++.h>
using namespace std;const int N=650;vector<int>dv[N+1];int S[N+1],xx[N];int gen(const int*t,bool savex=false){memset(S,0,sizeof(S));int E=0;for(int i=1;i<=N;i++){int h=0;for(int d:dv[i])h+=S[d];int v=h?(h>0?-1:1):t[i-1];if(savex)xx[i-1]=v;for(int d:dv[i]){S[d]+=v;E+=S[d]*S[d];}}return E;}void save(const int*t,int e){gen(t,true);ofstream f("/work/policybest.txt");for(int i=0;i<N;i++)f<<(xx[i]>0?'+':'-');f<<'\n';cerr<<"BEST "<<e<<"\n";}
int main(int argc,char**argv){for(int i=1;i<=N;i++)for(int d=1;d<=i;d++)if(i%d==0)dv[i].push_back(d);int secs=argc>1?atoi(argv[1]):20;mt19937 rng(argc>2?atoi(argv[2]):1);int t[N],bestt[N],cand[N];int mask=9622;for(int i=0;i<N;i++)t[i]=(mask>>(i%15)&1)?1:-1; ifstream ff("/work/policybest.txt"); char cc; int nn=0; while(ff>>cc && nn<N)t[nn++]=(cc=='+'?1:-1); int e=gen(t),best=e;memcpy(bestt,t,sizeof t);save(t,e);auto st=chrono::steady_clock::now();long long evals=0;
// repeated steepest single-policy-bit descent
for(int round=0;round<100;round++){int be=e,bi=-1;for(int i=0;i<N;i++){t[i]=-t[i];int ne=gen(t);evals++;t[i]=-t[i];if(ne<be){be=ne;bi=i;}}if(bi<0)break;t[bi]=-t[bi];e=be;cerr<<"descent "<<round<<" e "<<e<<" bit "<<bi<<"\n";if(e<best){best=e;memcpy(bestt,t,sizeof t);save(t,e);}}
cerr<<"single local "<<e<<"\n";
// annealed policy search, regularly return to global best
memcpy(t,bestt,sizeof t);e=best;int since=0;
while(chrono::duration<double>(chrono::steady_clock::now()-st).count()<secs){int i=rng()%N;t[i]=-t[i];int ne=gen(t);evals++;int delta=ne-e;double elapsed=chrono::duration<double>(chrono::steady_clock::now()-st).count();double T=25.0; // energies deltas typically small
 if(delta<=0 || uniform_real_distribution<double>(0,1)(rng)<exp(-delta/T)){e=ne;if(e<best){best=e;memcpy(bestt,t,sizeof t);save(t,e);since=0;}else since++;}else{t[i]=-t[i];since++;}
 if(since>20000){memcpy(t,bestt,sizeof t);e=best;for(int k=0;k<1+rng()%8;k++){int j=rng()%N;t[j]=-t[j];}e=gen(t);since=0;}
}
gen(bestt,true);ofstream f("/work/policybest.txt");for(int i=0;i<N;i++)f<<(xx[i]>0?'+':'-');f<<'\n';cerr<<"evals "<<evals<<" best "<<best<<"\n";
}

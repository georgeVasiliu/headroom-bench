#include <bits/stdc++.h>
using namespace std;static const int N=178;
struct RNG{uint64_t s;RNG(uint64_t x):s(x){}inline uint64_t next(){uint64_t x=s;x^=x>>12;x^=x<<25;x^=x>>27;s=x;return x*2685821657736338717ULL;}inline int idx(int n){return(int)(((__uint128_t)next()*n)>>64);}};
struct State{int8_t a[N];int c[N],e;void calc(){e=0;memset(c,0,sizeof(c));for(int k=1;k<N;k++){int x=0;for(int i=0;i<N-k;i++)x+=a[i]*a[i+k];c[k]=x;e+=x*x;}}inline int delta(int j)const{int aj=a[j],d=4*(N-1);for(int l=0;l<j;l++)d-=4*aj*a[l]*c[j-l];for(int l=j+1;l<N;l++)d-=4*aj*a[l]*c[l-j];for(int k=1,m=min(j,N-1-j);k<=m;k++)d+=8*a[j-k]*a[j+k];return d;}inline void flip(int j){int aj=a[j];for(int k=1;k<=j;k++)c[k]-=2*aj*a[j-k];for(int k=1;k<N-j;k++)c[k]-=2*aj*a[j+k];a[j]=-aj;e=0;for(int k=1;k<N;k++)e+=c[k]*c[k];}};
string str(const State&s){string x;for(int i=0;i<N;i++)x+=s.a[i]>0?'+':'-';return x;}void save(const State&s){ofstream f("/work/solution.tmp");f<<str(s)<<"\n";f.close();rename("/work/solution.tmp","/work/solution.txt");}
int main(int argc,char**argv){double secs=argc>1?atof(argv[1]):20;int tenure=argc>2?atoi(argv[2]):20;int stall=argc>3?atoi(argv[3]):100000;uint64_t seed=argc>4?strtoull(argv[4],0,10):123;RNG rng(seed);State best;best.e=INT_MAX;auto start=chrono::steady_clock::now();long long iter=0,lastbest=0;int runs=0;State s;
while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){runs++;for(int i=0;i<N;i++)s.a[i]=(rng.next()&1)?1:-1;s.calc();int tabu[N]={};lastbest=iter;int localbest=s.e;
 while(iter-lastbest<stall && chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){int bd=INT_MAX,bj=-1,ties=0;for(int j=0;j<N;j++){int d=s.delta(j);if(iter<tabu[j]&&s.e+d>=best.e)continue;if(d<bd){bd=d;bj=j;ties=1;}else if(d==bd&&rng.idx(++ties)==0)bj=j;}if(bj<0)break;s.flip(bj);tabu[bj]=iter+tenure+rng.idx(max(1,tenure/2))+1;iter++;
  if(s.e<localbest){localbest=s.e;lastbest=iter;}
  if(s.e<best.e){best=s;save(best);fprintf(stderr,"best %d run %d iter %lld time %.2f\n",best.e,runs,iter,chrono::duration<double>(chrono::steady_clock::now()-start).count());}
 }
 fprintf(stderr,"restart run %d localbest %d best %d iter %lld time %.2f\n",runs,localbest,best.e,iter,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
cerr<<"DONE runs "<<runs<<" iter "<<iter<<" best "<<best.e<<"\n";}

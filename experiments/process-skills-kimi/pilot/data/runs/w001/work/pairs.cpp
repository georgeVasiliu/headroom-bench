#include <bits/stdc++.h>
using namespace std;static const int N=178;
struct RNG{uint64_t s;RNG(uint64_t x):s(x){}inline uint64_t next(){uint64_t x=s;x^=x>>12;x^=x<<25;x^=x>>27;s=x;return x*2685821657736338717ULL;}inline int idx(int n){return(int)(((__uint128_t)next()*n)>>64);}};
struct State{int8_t a[N];int c[N],e;void calc(){e=0;memset(c,0,sizeof(c));for(int k=1;k<N;k++){int x=0;for(int i=0;i<N-k;i++)x+=a[i]*a[i+k];c[k]=x;e+=x*x;}}inline int delta(int j)const{int aj=a[j],d=4*(N-1);for(int l=0;l<j;l++)d-=4*aj*a[l]*c[j-l];for(int l=j+1;l<N;l++)d-=4*aj*a[l]*c[l-j];for(int k=1,m=min(j,N-1-j);k<=m;k++)d+=8*a[j-k]*a[j+k];return d;}inline int pairDelta(int j,int l)const{int aj=a[j],al=a[l],d=0;for(int k=1;k<N;k++){int sj=0,sl=0;if(j>=k)sj+=a[j-k];if(j+k<N)sj+=a[j+k];if(l>=k)sl+=a[l-k];if(l+k<N)sl+=a[l+k];int dj=-2*aj*sj,dl=-2*al*sl,dd=dj+dl;if(k==abs(j-l))dd+=4*aj*al;d+=2*c[k]*dd+dd*dd;}return d;}inline void flip(int j){int aj=a[j];for(int k=1;k<=j;k++)c[k]-=2*aj*a[j-k];for(int k=1;k<N-j;k++)c[k]-=2*aj*a[j+k];a[j]=-aj;e=0;for(int k=1;k<N;k++)e+=c[k]*c[k];}};
string str(const State&s){string x;for(int i=0;i<N;i++)x+=s.a[i]>0?'+':'-';return x;}void save(const State&s){ofstream f("/work/pairsolution.tmp");f<<str(s)<<"\n";f.close();rename("/work/pairsolution.tmp","/work/pairsolution.txt");}
int main(int argc,char**argv){double secs=argc>1?atof(argv[1]):20;uint64_t seed=argc>2?strtoull(argv[2],0,10):123;RNG rng(seed);State best;best.e=INT_MAX;auto start=chrono::steady_clock::now();int runs=0,moves=0;long long pairtests=0;
while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){State s;for(int i=0;i<N;i++)s.a[i]=(rng.next()&1)?1:-1;s.calc();runs++;int pm=0;
 while(1){ // steepest single descent
  while(1){int bd=0,bj=-1;for(int j=0;j<N;j++){int d=s.delta(j);if(d<bd){bd=d;bj=j;}}if(bj<0)break;s.flip(bj);moves++;}
  int bd=0,bj=-1,bl=-1;for(int j=0;j<N-1;j++)for(int l=j+1;l<N;l++){int d=s.pairDelta(j,l);pairtests++;if(d<bd){bd=d;bj=j;bl=l;}}
  if(bj<0)break;s.flip(bj);s.flip(bl);pm++;moves++;
  if(s.e<best.e){best=s;save(best);fprintf(stderr,"best %d run %d pm %d time %.2f\n",best.e,runs,pm,chrono::duration<double>(chrono::steady_clock::now()-start).count());}
 }
 if(s.e<best.e){best=s;save(best);}fprintf(stderr,"local %d run %d pairmoves %d best %d time %.2f\n",s.e,runs,pm,best.e,chrono::duration<double>(chrono::steady_clock::now()-start).count());
}
cerr<<"DONE runs "<<runs<<" moves "<<moves<<" pairtests "<<pairtests<<" best "<<best.e<<"\n";}

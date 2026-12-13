#include <bits/stdc++.h>
using namespace std;
static const int N=178;
struct RNG { uint64_t s; RNG(uint64_t x):s(x){} inline uint64_t next(){ uint64_t x=s; x^=x>>12; x^=x<<25; x^=x>>27; s=x; return x*2685821657736338717ULL;} inline int idx(int n){return (int)(((__uint128_t)next()*n)>>64);} inline double uni(){return (next()>>11)*(1.0/9007199254740992.0);} };
struct State {
 int8_t a[N]; int c[N]; int e;
 void calc(){e=0; memset(c,0,sizeof(c)); for(int k=1;k<N;k++){int x=0;for(int i=0;i<N-k;i++)x+=a[i]*a[i+k];c[k]=x;e+=x*x;}}
 inline int delta(int j) const {
  int aj=a[j], d=4*(N-1);
  // sum by l gives simple consecutive autocorrelation access on each side
  for(int l=0;l<j;l++) d-=4*aj*a[l]*c[j-l];
  for(int l=j+1;l<N;l++) d-=4*aj*a[l]*c[l-j];
  int m=min(j,N-1-j);
  for(int k=1;k<=m;k++) d+=8*a[j-k]*a[j+k];
  return d;
 }
 inline void flip(int j){
  int aj=a[j];
  for(int k=1;k<=j;k++) c[k]-=2*aj*a[j-k];
  for(int k=1;k<N-j;k++) c[k]-=2*aj*a[j+k];
  a[j]=-aj; calcEonly();
 }
 inline void calcEonly(){e=0;for(int k=1;k<N;k++)e+=c[k]*c[k];}
};
string str(const State&s){string x;for(int i=0;i<N;i++)x+=s.a[i]>0?'+':'-';return x;}
void save(const State&s,const string&fn){ofstream f(fn+".tmp");f<<str(s)<<"\n";f.close();rename((fn+".tmp").c_str(),fn.c_str());}
int main(int argc,char**argv){
 double secs=argc>1?atof(argv[1]):20; uint64_t seed=argc>2?strtoull(argv[2],0,10):chrono::high_resolution_clock::now().time_since_epoch().count();
 RNG rng(seed); State best; best.e=INT_MAX; auto start=chrono::steady_clock::now(); long long steps=0; int runs=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){
  State s; for(int i=0;i<N;i++)s.a[i]=(rng.next()&1)?1:-1;s.calc(); runs++;
  // repeated geometric cooling / reheating
  for(int cycle=0;cycle<4;cycle++){
   double t0=150.0, t1=0.7; int total=500000; double alpha=pow(t1/t0,1.0/total), t=t0;
   for(int it=0;it<total;it++,steps++){
    t*=alpha; int j=rng.idx(N); int d=s.delta(j);
    if(d<=0 || rng.uni()<exp(-d/t)){s.flip(j);if(s.e<best.e){best=s;save(best,"/work/solution.txt");fprintf(stderr,"best %d run %d step %lld time %.2f\n",best.e,runs,steps,chrono::duration<double>(chrono::steady_clock::now()-start).count());}}
    if((it&65535)==0 && chrono::duration<double>(chrono::steady_clock::now()-start).count()>=secs)break;
   }
   // kick from best or keep state with reheat
   if(cycle<3){for(int q=0;q<8;q++){int j=rng.idx(N);s.flip(j);}}
  }
 }
 cerr<<"DONE steps "<<steps<<" runs "<<runs<<" best "<<best.e<<"\n";
}

#include <bits/stdc++.h>
using namespace std;
static const int N=650;
struct RNG { uint64_t s; RNG(uint64_t x):s(x){} inline uint64_t next(){ uint64_t x=s; x^=x>>12; x^=x<<25; x^=x>>27; s=x; return x*2685821657736338717ULL; } inline uint32_t u32(){return next()>>32;} inline int integer(int n){return (uint64_t(u32())*n)>>32;} inline double unit(){return (next()>>11)*(1.0/9007199254740992.0);} };
struct State {
 int x[N+1], q[N+1], off[N+1]; vector<int> s; vector<vector<int>> ds; long long E;
 State():s(50000),ds(N+1){int z=0;for(int d=1;d<=N;d++){q[d]=N/d;off[d]=z;z+=q[d]+1;}s.resize(z);for(int i=1;i<=N;i++)for(int d=1;d*d<=i;d++)if(i%d==0){ds[i].push_back(d);if(d*d!=i)ds[i].push_back(i/d);} }
 void init(RNG &r, int mode=0){ for(int i=1;i<=N;i++) x[i]=(mode==1?(i&1?1:-1):(r.next()&1?1:-1)); recalc(); }
 void load(string p){ifstream f(p);string z((istreambuf_iterator<char>(f)),{}),a;for(char c:z)if(c=='+'||c=='-')a+=c;if(a.size()==N)for(int i=1;i<=N;i++)x[i]=a[i-1]=='+'?1:-1;recalc();}
 void recalc(){E=0;for(int d=1;d<=N;d++){int t=0;int *v=s.data()+off[d];v[0]=0;for(int k=1;k<=q[d];k++){t+=x[k*d];v[k]=t;E+=(long long)t*t;}}}
 inline long long delta(int i) const {int cnt=0,sum=0;for(int d:ds[i]){int k=i/d;const int *v=s.data()+off[d];for(int m=k;m<=q[d];m++){sum+=v[m];cnt++;}}return 4LL*(cnt-x[i]*sum);}
 inline void flip(int i){int a=x[i];E+=delta(i);for(int d:ds[i]){int k=i/d;int *v=s.data()+off[d];for(int m=k;m<=q[d];m++)v[m]-=2*a;}x[i]=-a;}
};
static int CC[N+1][N+1];
void initCC(State &a){for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){int c=0,g=std::gcd(i,j);for(int d=1;d<=g;d++)if(g%d==0)c+=max(0,a.q[d]-max(i/d,j/d)+1);CC[i][j]=CC[j][i]=c;}}
void save(const State &a,string path){string z;for(int i=1;i<=N;i++)z+=a.x[i]>0?'+':'-';ofstream f(path);f<<z<<"\n";}
void descend(State &a,string path){
 long long rounds=0; vector<long long> de(N+1);
 while(true){for(int i=1;i<=N;i++)de[i]=a.delta(i);long long bd=0;int bi=0,bj=0;
  for(int i=1;i<=N;i++){if(de[i]<bd){bd=de[i];bi=i;bj=0;}for(int j=i+1;j<=N;j++){long long v=de[i]+de[j]+8LL*a.x[i]*a.x[j]*CC[i][j];if(v<bd){bd=v;bi=i;bj=j;}}}
  if(!bi){
   int bk=0;
   for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
    long long base=de[i]+de[j]+8LL*a.x[i]*a.x[j]*CC[i][j];
    for(int k=j+1;k<=N;k++){
     long long v=base+de[k]+8LL*(a.x[i]*a.x[k]*CC[i][k]+a.x[j]*a.x[k]*CC[j][k]);
     if(v<bd){bd=v;bi=i;bj=j;bk=k;}
    }
   }
   if(!bi)break;a.flip(bi);a.flip(bj);a.flip(bk);rounds++;cerr<<"triple E "<<a.E<<" delta "<<bd<<" flip "<<bi<<" "<<bj<<" "<<bk<<"\n";save(a,path);continue;
  }
  a.flip(bi);if(bj)a.flip(bj);rounds++;cerr<<"descent "<<rounds<<" E "<<a.E<<" delta "<<bd<<" flip "<<bi<<" "<<bj<<"\n";save(a,path);
 }
 cerr<<"descent done rounds "<<rounds<<" E "<<a.E<<"\n";
}
int main(int argc,char**argv){
 double secs=argc>1?atof(argv[1]):10; uint64_t seed=argc>2?strtoull(argv[2],0,10):chrono::high_resolution_clock::now().time_since_epoch().count(); string out=argc>3?argv[3]:"best.txt";
 RNG rng(seed);State a,best;initCC(a); if(argc>4 && string(argv[4])!="-")a.load(argv[4]);else a.init(rng);best=a; cerr<<"initial "<<a.E<<" seed "<<seed<<"\n";
 auto start=chrono::steady_clock::now();long long iter=0;int since=0; double T0=argc>5?atof(argv[5]):300,T1=argc>6?atof(argv[6]):0.3;
 while(true){
   if((iter&65535)==0){double elapsed=chrono::duration<double>(chrono::steady_clock::now()-start).count();if(elapsed>=secs)break;}
   static double elapsed=0,T=T0;
   if((iter&65535)==0){elapsed=chrono::duration<double>(chrono::steady_clock::now()-start).count();double frac=elapsed/secs;T=T0*pow(T1/T0,frac);}
   int i=1+rng.integer(N);long long de=a.delta(i);
   bool take=de<=0 || rng.unit()<exp(-double(de)/T);
   if(take){a.flip(i);if(a.E<best.E){best=a;save(best,out);since=0;}else since++;}
   iter++;
 }
 cerr<<"iters "<<iter<<" current "<<a.E<<" best "<<best.E<<"\n";State cur=a;descend(cur,out+".cur");if(cur.E<best.E)best=cur;descend(best,out);save(best,out);cout<<best.E<<"\n";
}

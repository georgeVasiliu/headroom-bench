#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <chrono>
#include <algorithm>
using namespace std;
static const int N=650;
static int C[N][N];
static int x[N]; static int h[N]; static long long E; static long long bE;
static int bx[N];
static void saveBest(const char*path){ FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
static inline void recompute(){
  for(int i=0;i<N;i++){ int s=0; const int*row=C[i]; for(int j=0;j<N;j++) if(j!=i) s+=row[j]*x[j]; h[i]=s; }
  E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*h[i];
}
static inline void flipk(int k){ int xk=x[k]; E-=4LL*(long long)xk*h[k]; const int*row=C[k];
  for(int j=0;j<N;j++) if(j!=k) h[j]-=2*row[j]*xk; x[k]=-xk; }
int main(int argc,char**argv){
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):1;
  double TL = argc>2?atof(argv[2]):10.0;
  const char*out = argc>3?argv[3]:"best.txt";
  const char*initf = argc>4?argv[4]:"";
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[i*d-1][j*d-1]+= Nd-max(i,j)+1;}
  mt19937_64 rng(seed);
  auto t0=chrono::steady_clock::now();
  auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  bE=1LL<<62;
  if(initf[0]){
    FILE*f=fopen(initf,"r"); int n=0; int ch; while((ch=fgetc(f))!=EOF){ if(ch=='+')x[n++]=1; else if(ch=='-')x[n++]=-1; } fclose(f);
    if(n==N){ recompute(); bE=E; memcpy(bx,x,sizeof(x)); }
  }
  vector<int> tabu(N,0);
  long long iter=0;
  while(el()<TL){
    if(bE==(1LL<<62)){ for(int i=0;i<N;i++) x[i]=(rng()&1)?1:-1; recompute(); }
    else { memcpy(x,bx,sizeof(x)); recompute(); }
    fill(tabu.begin(),tabu.end(),0);
    int stagn=0;
    long long lastImp=iter;
    long long localBest=E;
    while(el()<TL){
      // scan best allowed move
      int bestk=-1; long long bd=1LL<<62;
      for(int k=0;k<N;k++){
        long long d=-4LL*(long long)x[k]*h[k];
        if(tabu[k]>iter){
          if(E+d<bE){ bestk=k; bd=d; break; } // aspiration
          continue;
        }
        if(d<bd){bd=d;bestk=k;}
      }
      if(bestk<0) break;
      flipk(bestk);
      iter++;
      int tenure = 5 + (int)(rng()%10);
      tabu[bestk]=iter+tenure;
      if(E<bE){ bE=E; memcpy(bx,x,sizeof(x)); saveBest(out); fprintf(stderr,"E=%lld t=%.2f it=%lld\n",bE,el(),iter); stagn=0; }
      else stagn++;
      if(stagn>3000){
        // perturb: random k flips
        int kk=4+(int)(rng()%12);
        for(int t=0;t<kk;t++) flipk(rng()%N);
        fill(tabu.begin(),tabu.end(),0);
        stagn=0;
      }
    }
  }
  fprintf(stderr,"final bE=%lld iters=%lld\n",bE,iter);
  saveBest(out);
  printf("%lld\n",bE);
  return 0;
}

#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <chrono>
#include <algorithm>
#include <vector>
using namespace std;
static const int N=650;
static int C[N][N];
static long long bE; static signed char bx[N];
static void saveBest(const char*path){ FILE*f=fopen(path,"w"); for(int i=0;i<N;i++) fputc(bx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}
struct Ind { signed char x[N]; int h[N]; long long E; };
static inline void recompute(Ind&a){ for(int i=0;i<N;i++){int s=0;const int*row=C[i]; for(int j=0;j<N;j++) if(j!=i) s+=row[j]*a.x[j]; a.h[i]=s;} long long e=0; for(int i=0;i<N;i++) e+=(long long)a.x[i]*a.h[i]; a.E=e; }
static inline void flip(Ind&a,int k){ int xk=a.x[k]; a.E-=4LL*(long long)xk*a.h[k]; const int*row=C[k]; for(int j=0;j<N;j++) if(j!=k) a.h[j]-=2*row[j]*xk; a.x[k]=-xk; }
static void descend(Ind&a){
  while(true){ int best=-1; long long bd=0;
    for(int k=0;k<N;k++){ long long d=-4LL*(long long)a.x[k]*a.h[k]; if(d<bd){bd=d;best=k;} }
    if(best<0) return; flip(a,best); }
}
static mt19937_64 rng;
static void report(Ind&a,const char*out,double t){
  if(a.E<bE){ bE=a.E; memcpy(bx,a.x,sizeof(a.x)); saveBest(out); fprintf(stderr,"E=%lld t=%.2f\n",bE,t); }
}
int main(int argc,char**argv){
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
  double TL=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"best.txt";
  const char*initf=argc>4?argv[4]:"";
  int POP=argc>5?atoi(argv[5]):24;
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[i*d-1][j*d-1]+= Nd-max(i,j)+1;}
  rng.seed(seed);
  auto t0=chrono::steady_clock::now();
  auto el=[&](){return chrono::duration<double>(chrono::steady_clock::now()-t0).count();};
  bE=1LL<<62;
  vector<Ind> pop(POP);
  // seed population
  for(int p=0;p<POP;p++){
    for(int i=0;i<N;i++) pop[p].x[i]=(rng()&1)?1:-1;
    recompute(pop[p]); descend(pop[p]); report(pop[p],out,el());
  }
  if(initf[0]){ FILE*f=fopen(initf,"r"); int n=0,ch; Ind a; while((ch=fgetc(f))!=EOF){ if(ch=='+')a.x[n++]=1; else if(ch=='-')a.x[n++]=-1;} fclose(f); if(n==N){ recompute(a); descend(a); int w=0; for(int p=1;p<POP;p++) if(pop[p].E>pop[w].E) w=p; if(a.E<pop[w].E) pop[w]=a; report(a,out,el()); } }
  long long children=0;
  Ind child;
  while(el()<TL){
    int p1=rng()%POP, p2=rng()%POP;
    if(p1==p2) continue;
    // sparse crossover: child = pop[p1], copy some positions from pop[p2]
    child=pop[p1];
    int frac = 20 + (int)(rng()%120); // out of 650 positions
    for(int t=0;t<frac;t++){ int pos=rng()%N; if(child.x[pos]!=pop[p2].x[pos]) flip(child,pos); }
    descend(child);
    children++;
    // replacement: worst if child better (with diversity: skip exact duplicates by E equality)
    int w=0; for(int p=1;p<POP;p++) if(pop[p].E>pop[w].E) w=p;
    if(child.E<pop[w].E){
      bool dup=false; for(int p=0;p<POP;p++) if(pop[p].E==child.E){dup=true;break;}
      if(!dup) pop[w]=child;
    }
    report(child,out,el());
    if((children&1023)==0){
      // occasional full restart of a random individual (diversity injection)
      int p=rng()%POP; for(int i=0;i<N;i++) pop[p].x[i]=(rng()&1)?1:-1; recompute(pop[p]); descend(pop[p]); report(pop[p],out,el());
    }
  }
  fprintf(stderr,"final E=%lld children=%lld\n",bE,children);
  saveBest(out); printf("%lld\n",bE);
  return 0;
}

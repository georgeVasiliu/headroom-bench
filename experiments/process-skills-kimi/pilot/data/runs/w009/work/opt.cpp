#include <bits/stdc++.h>
using namespace std;
const int N=650;
static int A[N][N];
static int x[N], h[N], bestx[N];
long long C;
long long energy(const int *xx){long long e=0;for(int d=1;d<=N;d++){int s=0;for(int i=d;i<=N;i+=d){s+=xx[i-1];e+=(long long)s*s;}}return e;}
void initA(){memset(A,0,sizeof(A));C=0;for(int d=1;d<=N;d++){int L=N/d;C+=(long long)L*(L+1)/2;for(int k=1;k<=L;k++)for(int l=k+1;l<=L;l++){int w=2*(L-l+1);A[k*d-1][l*d-1]+=w;A[l*d-1][k*d-1]+=w;}}}
void inith(){for(int i=0;i<N;i++){int v=0;for(int j=0;j<N;j++)v+=A[i][j]*x[j];h[i]=v;}}
inline int delta(int i){return -2*x[i]*h[i];}
inline void flip(int i,long long &e){int old=x[i];e+=-2LL*old*h[i];x[i]=-old;int a=-2*old;for(int j=0;j<N;j++)h[j]+=a*A[i][j];}
void savebest(long long e, const char*out){ofstream f(out);for(int i=0;i<N;i++)f<<(bestx[i]>0?'+':'-');f<<'\n';cerr<<"BEST "<<e<<" check "<<energy(bestx)<<" score "<<1000000000LL/e<<"\n";}
int main(int argc,char**argv){initA();cerr<<"C="<<C<<"\n";int secs=argc>1?atoi(argv[1]):20;int seed=argc>2?atoi(argv[2]):1;const char*out=argc>3?argv[3]:"/work/solution.txt";mt19937 rng(seed);for(int i=0;i<N;i++)x[i]=(rng()&1)?1:-1;long long e=energy(x);cerr<<"initial "<<e<<"\n";auto start=chrono::steady_clock::now();long long global=e;memcpy(bestx,x,sizeof(x));savebest(global,out);long long steps=0;int restart=0;
while(chrono::duration<double>(chrono::steady_clock::now()-start).count()<secs){restart++;
 // simulated annealing in geometric stages
 inith(); e=energy(x);
 double T0=1200, T1=2; int stageSteps=2000000;
 for(int st=0;st<stageSteps;st++){
   double frac=(double)st/stageSteps; double T=T0*pow(T1/T0,frac);
   int i=rng()%N;int de=delta(i);
   if(de<=0 || (de<20000 && (rng()/(double)rng.max())<exp(-de/T))){flip(i,e);if(e<global){global=e;memcpy(bestx,x,sizeof(x));savebest(global,out);}}
 }
 steps+=stageSteps;
 // greedy
 inith();e=energy(x);while(1){int bi=-1,bd=0;for(int i=0;i<N;i++){int de=delta(i);if(de<bd){bd=de;bi=i;}}if(bi<0)break;flip(bi,e);if(e<global){global=e;memcpy(bestx,x,sizeof(x));savebest(global,out);}}
 cerr<<"restart "<<restart<<" local "<<e<<" global "<<global<<"\n";
 // next random restart
 for(int i=0;i<N;i++)x[i]=(rng()&1)?1:-1;
}
cerr<<"steps "<<steps<<"\n";memcpy(x,bestx,sizeof(x));inith();cerr<<"final "<<energy(x)<<"\n";
}

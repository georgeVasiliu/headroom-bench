#include <bits/stdc++.h>
using namespace std;const int N=650;static int A[N][N],x[N],h[N],bestx[N];long long energy(const int*xx){long long e=0;for(int d=1;d<=N;d++){int s=0;for(int i=d;i<=N;i+=d){s+=xx[i-1];e+=s*s;}}return e;}void initA(){for(int d=1;d<=N;d++){int L=N/d;for(int k=1;k<=L;k++)for(int l=k+1;l<=L;l++){int w=2*(L-l+1);A[k*d-1][l*d-1]+=w;A[l*d-1][k*d-1]+=w;}}}void inith(){for(int i=0;i<N;i++){h[i]=0;for(int j=0;j<N;j++)h[i]+=A[i][j]*x[j];}}inline int de(int i){return-2*x[i]*h[i];}inline void flip(int i,long long&e){int o=x[i];e+=-2LL*o*h[i];x[i]=-o;for(int j=0;j<N;j++)h[j]-=2*o*A[i][j];}void save(long long e,const char*out){ofstream f(out);for(int i=0;i<N;i++)f<<(bestx[i]>0?'+':'-');f<<'\n';cerr<<"BEST "<<e<<"\n";}
int main(int argc,char**argv){initA();int secs=argc>1?atoi(argv[1]):30;const char*in=argc>2?argv[2]:"/work/solution.txt";const char*out=argc>3?argv[3]:"/work/solution.txt";int seed=argc>4?atoi(argv[4]):1;mt19937 rng(seed);ifstream f(in);char c;int n=0;while(f>>c&&n<N)x[n++]=(c=='+'?1:-1);long long e=energy(x),best=e;memcpy(bestx,x,sizeof x);inith();vector<int>ds;for(int i=0;i<N;i++)ds.push_back(de(i));sort(ds.begin(),ds.end());cerr<<"start "<<e<<" deltas ";for(int k=0;k<10;k++)cerr<<ds[k*N/10/10]<<" ";cerr<<" median "<<ds[N/2]<<" max "<<ds.back()<<"\n";auto st=chrono::steady_clock::now();long long attempts=0;int cycle=0;
while(chrono::duration<double>(chrono::steady_clock::now()-st).count()<secs){cycle++;memcpy(x,bestx,sizeof x);inith();e=best;
 // perturbation then geometric annealing
 int M=1000000;double T0=(cycle%3==0?80:(cycle%3==1?30:12)),T1=.25;
 for(int k=0;k<M;k++){attempts++;double T=T0*pow(T1/T0,(double)k/M);int i=rng()%N;int d=de(i);if(d<=0 || (d<1000&&uniform_real_distribution<double>(0,1)(rng)<exp(-d/T))){flip(i,e);if(e<best){best=e;memcpy(bestx,x,sizeof x);save(best,out);}}}
 // steepest
 while(1){int bi=-1,bd=0;for(int i=0;i<N;i++)if(de(i)<bd){bd=de(i);bi=i;}if(bi<0)break;flip(bi,e);if(e<best){best=e;memcpy(bestx,x,sizeof x);save(best,out);}}
 cerr<<"cycle "<<cycle<<" T "<<T0<<" local "<<e<<" best "<<best<<"\n";
}
cerr<<"attempts "<<attempts<<" best "<<best<<"\n";
}

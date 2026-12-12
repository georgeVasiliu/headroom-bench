#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1], best[N+1];
static int C[N+1][N+1];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long computeE(void){
  long long e=0; for(int d=1;d<=N;d++){ int L=N/d,s=0; for(int i=1;i<=L;i++){ s+=x[i*d]; e+=(long long)s*s;} } return e;
}
static long long computeEq(void){ // via C matrix
  long long e=0; for(int i=1;i<=N;i++) for(int j=1;j<=N;j++) e += (long long)C[i][j]*x[i]*x[j]; return e;
}
static void save(const char*p){
  FILE*f=fopen(p,"w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int S_[64], k, ys[64];
static int Lc[64];
static int h[N+1];
static long long bestV; static int besty[64];
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0;
  int seed=argc>2?atoi(argv[2]):1;
  const char*inp=argc>3?argv[3]:"c14.txt";
  const char*outp=argc>4?argv[4]:"/work/lns.txt";
  k=argc>5?atoi(argv[5]):16;
  int pmax=argc>6?atoi(argv[6]):0;
  rs=0x9E3779B97F4A7C15ULL*(seed+1)+77; for(int i=0;i<10;i++) rnd();
  { FILE*f=fopen(inp,"r"); int c,n=0; while((c=fgetc(f))!=EOF){ if(c=='+')x[++n]=1; else if(c=='-')x[++n]=-1;} fclose(f); if(n!=N){fprintf(stderr,"bad\n");return 1;} }
  memset(C,0,sizeof(C));
  for(int d=1;d<=N;d++){ int L=N/d; for(int i=1;i<=L;i++) for(int j=i;j<=L;j++){ int v=L-j+1; C[i*d][j*d]+=v; if(i!=j) C[j*d][i*d]+=v; } }
  E=computeE(); if(computeEq()!=E){ fprintf(stderr,"mismatch %lld %lld\n",E,computeEq()); return 1; }
  long long bestE=E; memcpy(best,x,sizeof(x)); save(outp);
  clock_t t0=clock(); long long nsub=0, nimp=0, lastImp=0;
  int order[N+1];
  while(1){
    if((nsub&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    nsub++;
    // choose subset: random distinct
    for(int i=1;i<=N;i++) order[i-1]=i;
    for(int i=0;i<k;i++){ int j=i+(int)(rnd()%(N-i)); int t=order[i];order[i]=order[j];order[j]=t; }
    for(int i=0;i<k;i++) S_[i]=order[i];
    // h_i = sum_{j != i} C[i][j] x_j
    for(int i=1;i<=N;i++){ int s=0; for(int j=1;j<=N;j++) if(j!=i) s+=C[i][j]*x[j]; h[i]=s; }
    // y init
    for(int i=0;i<k;i++){ ys[i]=x[S_[i]]; }
    // Lc[i] = 2*(h_{S_i} - sum_{j in S, j!=i} C x_j)
    for(int i=0;i<k;i++){ int s=0; for(int j=0;j<k;j++) if(j!=i) s+=C[S_[i]][S_[j]]*x[S_[j]]; Lc[i]=2*(h[S_[i]]-s); }
    // current V
    long long V=0; for(int i=0;i<k;i++) V += (long long)Lc[i]*ys[i]; 
    for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) V += 2LL*C[S_[i]][S_[j]]*ys[i]*ys[j];
    bestV=V; for(int i=0;i<k;i++) besty[i]=ys[i];
    long long tot=1LL<<k;
    for(long long t=1;t<tot;t++){
      int p=__builtin_ctzll(t);
      int s=0; for(int j=0;j<k;j++) if(j!=p) s+=C[S_[p]][S_[j]]*ys[j];
      V += -2LL*ys[p]*(Lc[p]+2LL*s);
      ys[p]=-ys[p];
      if(V<bestV){ bestV=V; for(int i=0;i<k;i++) besty[i]=ys[i]; }
    }
    if(bestV<V || bestV<V){}
    // apply if improves: compute current V (V was modified); recompute cur V
    long long Vcur=0; for(int i=0;i<k;i++) Vcur += (long long)Lc[i]*x[S_[i]];
    for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) Vcur += 2LL*C[S_[i]][S_[j]]*x[S_[i]]*x[S_[j]];
    if(bestV<Vcur){
      for(int i=0;i<k;i++) if(besty[i]!=x[S_[i]]) x[S_[i]]=besty[i];
      E=computeE(); nimp++; lastImp=nsub;
      if(E<bestE){ bestE=E; memcpy(best,x,sizeof(x)); save(outp); }
    } else {
      if(pmax && nsub-lastImp> 200){ // perturb
        int r=1+(int)(rnd()%pmax); for(int q=0;q<r;q++){ int p=1+(int)(rnd()%N); x[p]=-x[p]; }
        E=computeE(); lastImp=nsub;
      }
    }
  }
  printf("seed=%d k=%d bestE=%lld score=%lld subs=%lld imps=%lld\n",seed,k,bestE,1000000000LL/bestE,nsub,nimp);
  return 0;
}

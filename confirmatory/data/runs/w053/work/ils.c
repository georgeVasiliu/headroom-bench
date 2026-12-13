#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1], best[N+1], cur[N+1];
static int C[N+1][N+1];
static long long E,bestE,curLoc;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long computeE(void){ long long e=0; for(int d=1;d<=N;d++){ int L=N/d,s=0; for(int i=1;i<=L;i++){ s+=x[i*d]; e+=(long long)s*s;} } return e; }
static void save(const char*p){ FILE*f=fopen(p,"w"); for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int S_[64],k,ys[64],Lc[64],h[N+1],order[N];
static int curset[64]; static long long VcurCache;
static int one_subset(void){ // returns 1 if improved
  for(int i=0;i<N;i++) order[i]=i+1;
  for(int i=0;i<k;i++){ int j=i+(int)(rnd()%(N-i)); int t=order[i];order[i]=order[j];order[j]=t; }
  for(int i=0;i<k;i++) S_[i]=order[i];
  for(int i=0;i<k;i++) h[i]=0;
  for(int i=0;i<k;i++){ int si=S_[i],s=0; for(int j=1;j<=N;j++) if(j!=si) s+=C[si][j]*x[j]; h[i]=s; }
  for(int i=0;i<k;i++){ int s=0; for(int j=0;j<k;j++) if(j!=i) s+=C[S_[i]][S_[j]]*x[S_[j]]; Lc[i]=2*(h[i]-s); }
  long long V=0; for(int i=0;i<k;i++){ ys[i]=x[S_[i]]; V+=(long long)Lc[i]*ys[i]; }
  for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) V+=2LL*C[S_[i]][S_[j]]*ys[i]*ys[j];
  long long V0=V; int besty[64]; for(int i=0;i<k;i++) besty[i]=ys[i];
  long long tot=1LL<<k;
  for(long long t=1;t<tot;t++){
    int p=__builtin_ctzll(t); int s=0;
    for(int j=0;j<k;j++) if(j!=p) s+=C[S_[p]][S_[j]]*ys[j];
    V += -2LL*ys[p]*(Lc[p]+2LL*s); ys[p]=-ys[p];
    if(V<V0){ V0=V; for(int i=0;i<k;i++) besty[i]=ys[i]; }
  }
  if(V0<V-0+0 && 1){}
  // current V recomputed
  long long Vc=0; for(int i=0;i<k;i++) Vc+=(long long)Lc[i]*x[S_[i]];
  for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) Vc+=2LL*C[S_[i]][S_[j]]*x[S_[i]]*x[S_[j]];
  if(V0<Vc){ for(int i=0;i<k;i++) if(besty[i]!=x[S_[i]]) x[S_[i]]=besty[i]; E+=V0-Vc; return 1; }
  return 0;
}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0; int seed=argc>2?atoi(argv[2]):1;
  const char*inp=argc>3?argv[3]:"d101.txt"; const char*outp=argc>4?argv[4]:"/work/ilsout.txt";
  k=argc>5?atoi(argv[5]):14; int pmax=argc>6?atoi(argv[6]):20; int pat=argc>7?atoi(argv[7]):40; int thr=argc>8?atoi(argv[8]):2;
  rs=0x243F6A8885A308D3ULL*(seed+3)+991; for(int i=0;i<10;i++) rnd();
  { FILE*f=fopen(inp,"r"); int c,n=0; while((c=fgetc(f))!=EOF){ if(c=='+')x[++n]=1; else if(c=='-')x[++n]=-1;} fclose(f); if(n!=N){fprintf(stderr,"bad\n");return 1;} }
  memset(C,0,sizeof(C));
  for(int d=1;d<=N;d++){ int L=N/d; for(int i=1;i<=L;i++) for(int j=i;j<=L;j++){ int v=L-j+1; C[i*d][j*d]+=v; if(i!=j) C[j*d][i*d]+=v; } }
  E=computeE(); bestE=E; memcpy(best,x,sizeof(x)); memcpy(cur,x,sizeof(x)); save(outp);
  clock_t t0=clock(); long long nacc=0,nsub=0;
  while(1){
    if((nsub&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    memcpy(x,cur,sizeof(x)); E=curLoc;
    int r=1+(int)(rnd()%pmax);
    for(int q=0;q<r;q++){ int p=1+(int)(rnd()%N); x[p]=-x[p]; }
    E=computeE();
    // LNS descent
    int miss=0;
    while(miss<pat){ nsub++; if(one_subset()){ miss=0; if(E<bestE){bestE=E;memcpy(best,x,sizeof(x));save(outp);} } else miss++; }
    if(E<=curLoc+(long long)(rnd()%(thr+1))){ memcpy(cur,x,sizeof(cur)); curLoc=E; nacc++; }
    if(curLoc>bestE+120){ memcpy(cur,best,sizeof(cur)); curLoc=bestE; }
  }
  save(outp);
  printf("seed=%d k=%d bestE=%lld score=%lld acc=%lld subs=%lld\n",seed,k,bestE,1000000000LL/bestE,nacc,nsub);
  return 0;
}

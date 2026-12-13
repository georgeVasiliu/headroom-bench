#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
static int N;
static int L[MAXN][MAXN];
static int T[MAXN][MAXN];
static int total;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int k){ return (int)(rnd()%(unsigned long long)k); }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static int tpair(int i,int j){
  int posj[MAXN];
  for(int c=0;c<N;c++) posj[L[j][c]]=c;
  int cnt=0;
  for(int c=0;c<N;c++){ int x=posj[L[i][c]]; if(x!=c && posj[L[i][x]]==c) cnt++; }
  return cnt>>1;
}
static void fullT(void){
  total=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ int t=tpair(i,j); T[i][j]=t; total+=t; }
}
static void upd_rowpair(int i,int j){
  if(i>j){int t=i;i=j;j=t;}
  if(i==j) return;
  total-=T[i][j]; T[i][j]=tpair(i,j); total+=T[i][j];
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++){ for(int j=0;j<N;j++) fprintf(f,"%d%s",L[i][j], j+1<N?" ":"\n"); }
  fclose(f);
}
static int load(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return 0;
  for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){ fclose(f); return 0; }
  fclose(f); return 1;
}
static int best; static int bestL[MAXN][MAXN];

/* move: pick random type */
static void do_row_switch(void){
  int i=rndint(N), j=rndint(N); if(i==j) return;
  int posj[MAXN], sig[MAXN];
  for(int c=0;c<N;c++) posj[L[j][c]]=c;
  for(int c=0;c<N;c++) sig[c]=posj[L[i][c]];
  int vis[MAXN]; memset(vis,0,sizeof(int)*N);
  int cyc[MAXN][MAXN]; int cycLen[MAXN]; int ncyc=0;
  for(int c=0;c<N;c++) if(!vis[c]){ int x=c,len=0; while(!vis[x]){vis[x]=1;cyc[ncyc][len++]=x;x=sig[x];} if(len>=2){cycLen[ncyc]=len;ncyc++;} }
  if(!ncyc) return;
  int p=rndint(ncyc);
  for(int k=0;k<cycLen[p];k++){ int c=cyc[p][k]; int t=L[i][c]; L[i][c]=L[j][c]; L[j][c]=t; }
  for(int k=0;k<N;k++){ if(k!=i) upd_rowpair(i,k); if(k!=j) upd_rowpair(j,k); }
  upd_rowpair(i,j);
}
static void do_col_switch(void){
  int a=rndint(N), b=rndint(N); if(a==b) return;
  int posb[MAXN], sig[MAXN];
  for(int r=0;r<N;r++) posb[L[r][b]]=r;
  for(int r=0;r<N;r++) sig[r]=posb[L[r][a]];
  int vis[MAXN]; memset(vis,0,sizeof(int)*N);
  int cyc[MAXN][MAXN]; int cycLen[MAXN]; int ncyc=0;
  for(int r=0;r<N;r++) if(!vis[r]){ int x=r,len=0; while(!vis[x]){vis[x]=1;cyc[ncyc][len++]=x;x=sig[x];} if(len>=2){cycLen[ncyc]=len;ncyc++;} }
  if(!ncyc) return;
  int p=rndint(ncyc);
  for(int k=0;k<cycLen[p];k++){ int r=cyc[p][k]; int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
  fullT();
}
static void do_sym_switch(void){
  int s=rndint(N), t=rndint(N); if(s==t) return;
  /* for each row r: cs=col of s, ct=col of t ; tau(r)= row r' with L[r'][cs]=t */
  int cs[MAXN], ct[MAXN];
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ if(L[r][c]==s) cs[r]=c; else if(L[r][c]==t) ct[r]=c; } }
  /* pos of t in each column */
  int tau[MAXN];
  for(int r=0;r<N;r++){ int col=ct[r]; for(int r2=0;r2<N;r2++) if(L[r2][col]==s){ tau[r]=r2; break; } }
  int vis[MAXN]; memset(vis,0,sizeof(int)*N);
  int cyc[MAXN][MAXN]; int cycLen[MAXN]; int ncyc=0;
  for(int r=0;r<N;r++) if(!vis[r]){ int x=r,len=0; while(!vis[x]){vis[x]=1;cyc[ncyc][len++]=x;x=tau[x];} if(len>=2){cycLen[ncyc]=len;ncyc++;} }
  if(!ncyc) return;
  int p=rndint(ncyc);
  for(int k=0;k<cycLen[p];k++){ int r=cyc[p][k]; int x=cs[r], y=ct[r]; L[r][x]=t; L[r][y]=s; }
  fullT();
}

int main(int argc,char**argv){
  const char*in=argv[1]; const char*out=argv[2];
  rs=strtoull(argv[3],0,10); if(!rs) rs=88172645463325252ULL;
  double T0=atof(argv[4]), T1=atof(argv[5]);
  long iters=atol(argv[6]);
  N=atoi(argv[7]);
  if(!load(in)){ fprintf(stderr,"load fail\n"); return 1; }
  fullT(); best=total; memcpy(bestL,L,sizeof(L));
  fprintf(stderr,"start %d\n",total);
  double Temp=T0;
  static int bl[MAXN][MAXN], bt[MAXN][MAXN]; int btot;
  for(long it=0; it<iters; it++){
    btot=total; memcpy(bl,L,sizeof(L)); memcpy(bt,T,sizeof(T));
    int type=rndint(3);
    if(type==0) do_row_switch(); else if(type==1) do_col_switch(); else do_sym_switch();
    int delta=total-btot;
    if(delta<0 && rndd()>exp((double)delta/Temp)){
      total=btot; memcpy(L,bl,sizeof(L)); memcpy(T,bt,sizeof(T));
    }
    if(total>best){ best=total; memcpy(bestL,L,sizeof(L)); save(out); fprintf(stderr,"it=%ld best=%d Temp=%.4f\n",it,best,Temp); }
    Temp*=0.9999995; if(Temp<T1) Temp=T1;
  }
  fprintf(stderr,"final best %d\n",best);
  return 0;
}

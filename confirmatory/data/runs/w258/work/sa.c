#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 32
static int N;
static int L[MAXN][MAXN];
static int pc[MAXN][MAXN];
static int pos[MAXN];
static unsigned rs;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static inline int ri(int k){ return (int)(rnd()%(unsigned)k); }
static inline double u01(void){ return (rnd()>>8)*(1.0/16777216.0); }

static int cyc2(int a,int b){
  int c,c2,cnt=0;
  for(c=0;c<N;c++) pos[L[a][c]]=c;
  for(c=0;c<N;c++){ c2=pos[L[b][c]]; if(c2!=c && pos[L[b][c2]]==c) cnt++; }
  return cnt>>1;
}
static long total_score(void){
  long s=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) s+=cyc2(a,b); return s;
}
static void save(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ if(c) fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f);} 
  fclose(f);
}
static void load(const char*path){
  FILE*f=fopen(path,"r");
  for(int r=0;r<N;r++) for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){ fprintf(stderr,"read err\n"); exit(1);} 
  fclose(f);
}
/* pick a cycle of sigma (permutation of N) : cols[] output, returns len */
static int pickcycle(int *sig,int *cols){
  int st=ri(N), k=0, c=st;
  if(ri(100)<55){ /* try find a 2-cycle */
    int off=ri(N);
    for(int i=0;i<N;i++){ int d=(off+i)%N; if(sig[sig[d]]==d && sig[d]!=d){ cols[0]=d; cols[1]=sig[d]; return 2; } }
  }
  do { cols[k++]=c; c=sig[c]; } while(c!=st && k<N);
  return k;
}
static int cols_[MAXN], sig_[MAXN];
static int rowtrade(int a,int b,int *cl,int *kout){
  for(int c=0;c<N;c++) pos[L[a][c]]=c;
  for(int c=0;c<N;c++) sig_[c]=pos[L[b][c]];
  int k=pickcycle(sig_,cols_);
  *kout=k;
  for(int i=0;i<k;i++) cl[i]=cols_[i];
  long oldsum=0;
  for(int t=0;t<N;t++){ if(t!=a) oldsum+=pc[a][t]; if(t!=b) oldsum+=pc[b][t]; }
  oldsum -= pc[a][b];
  for(int i=0;i<k;i++){ int c=cl[i]; int tmp=L[a][c]; L[a][c]=L[b][c]; L[b][c]=tmp; }
  long newsum=0;
  for(int t=0;t<N;t++){
    if(t!=a){ int v=cyc2(a,t); pc[a][t]=pc[t][a]=v; newsum+=v; }
    if(t!=b){ int v=cyc2(b,t); pc[b][t]=pc[t][b]=v; newsum+=v; }
  }
  newsum -= pc[a][b];
  return (int)(newsum-oldsum);
}
static void rowtrade_undo(int a,int b,int *cl,int k){
  for(int i=0;i<k;i++){ int c=cl[i]; int tmp=L[a][c]; L[a][c]=L[b][c]; L[b][c]=tmp; }
  for(int t=0;t<N;t++){
    if(t!=a){ int v=cyc2(a,t); pc[a][t]=pc[t][a]=v; }
    if(t!=b){ int v=cyc2(b,t); pc[b][t]=pc[t][b]=v; }
  }
}
/* column trade: swap entries between columns c1,c2 along a cycle of rows */
static int coltrade(int c1,int c2,int *cl,int *kout){
  /* sigma on rows: r -> r' with L[r][c2]=L[r'][c1] */
  for(int r=0;r<N;r++) pos[L[r][c1]]=r;   /* pos indexed by symbol */
  for(int r=0;r<N;r++) sig_[r]=pos[L[r][c2]];
  int k=pickcycle(sig_,cols_);
  *kout=k;
  for(int i=0;i<k;i++) cl[i]=cols_[i];
  /* affected row pairs: any pair containing a row in cl */
  long oldsum=0;
  for(int i=0;i<k;i++){ int r=cl[i];
    for(int t=0;t<N;t++) if(t!=r) oldsum+=pc[r][t];
  }
  for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) oldsum-=pc[cl[i]][cl[j]];
  for(int i=0;i<k;i++){ int r=cl[i]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
  long newsum=0;
  for(int i=0;i<k;i++){ int r=cl[i];
    for(int t=0;t<N;t++) if(t!=r){ int v=cyc2(r,t); pc[r][t]=pc[t][r]=v; newsum+=v; }
  }
  for(int i=0;i<k;i++) for(int j=i+1;j<k;j++) newsum-=pc[cl[i]][cl[j]];
  return (int)(newsum-oldsum);
}
static void coltrade_undo(int c1,int c2,int *cl,int k){
  for(int i=0;i<k;i++){ int r=cl[i]; int tmp=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=tmp; }
  for(int i=0;i<k;i++){ int r=cl[i];
    for(int t=0;t<N;t++) if(t!=r){ int v=cyc2(r,t); pc[r][t]=pc[t][r]=v; }
  }
}
int main(int argc,char**argv){
  /* args: n seed iters T0 T1 initfile outfile [targeted] */
  N=atoi(argv[1]); rs=(unsigned)atoi(argv[2])*2654435761u+12345u;
  long iters=atol(argv[3]); double T0=atof(argv[4]), T1=atof(argv[5]);
  if(rs==0) rs=88172645u;
  if(strcmp(argv[6],"rand")==0){
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) L[r][c]=(r+c)%N;
    /* randomize by random trades from cyclic square */
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) pc[r][c]=0;
  } else load(argv[6]);
  for(int a=0;a<N;a++) for(int b=a+1;b<N;b++){ int v=cyc2(a,b); pc[a][b]=pc[b][a]=v; }
  long score=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) score+=pc[a][b];
  long best=score;
  save(argv[7]);
  int cl[MAXN],k;
  double T=T0;
  double cool=pow(T1/T0,1.0/(double)iters);
  for(long it=0; it<iters; it++){
    int isrow = ri(100)<50;
    int delta;
    if(isrow){
      int a=ri(N), b=ri(N); if(a==b) { continue; }
      delta=rowtrade(a,b,cl,&k);
      if(delta>=0 || u01()<exp((double)delta/T)){
        score+=delta;
        if(score>best){ best=score; save(argv[7]); }
      } else { rowtrade_undo(a,b,cl,k); }
    } else {
      int a=ri(N), b=ri(N); if(a==b){ continue; }
      delta=coltrade(a,b,cl,&k);
      if(delta>=0 || u01()<exp((double)delta/T)){
        score+=delta;
        if(score>best){ best=score; save(argv[7]); }
      } else { coltrade_undo(a,b,cl,k); }
    }
    T*=cool;
  }
  printf("best %ld  final %ld\n", best, score);
  return 0;
}

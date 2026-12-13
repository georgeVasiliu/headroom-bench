#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int N;
static int L[20][20];
static int best[20][20];
static int bestScore=-1;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rd(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static int score(void){
  int tot=0;
  for(int r1=0;r1<N;r1++){
    for(int r2=r1+1;r2<N;r2++){
      int pos2[20];
      for(int c=0;c<N;c++) pos2[L[r2][c]]=c;
      int cnt=0;
      for(int c=0;c<N;c++){
        int d=pos2[L[r1][c]];
        if(d!=c && pos2[L[r1][d]]==c) cnt++;
      }
      tot+=cnt>>1;
    }
  }
  return tot;
}

static void saveBest(const char*out){
  FILE*f=fopen(out,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++) fprintf(f,"%d%s",best[r][c], c==N-1?"":" "); fprintf(f,"\n");}
  fclose(f);
}
static void considerBest(const char*out){
  int s=score();
  if(s>bestScore){ bestScore=s; memcpy(best,L,sizeof(L)); saveBest(out); }
}
static void transpose(void){
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){int t=L[i][j];L[i][j]=L[j][i];L[j][i]=t;}
}

/* random move; returns 1 if a move was applied */
static int genmove(int*cols){
  int r1=ri(N), r2=ri(N); if(r1==r2) return 0;
  int pos2[20];
  for(int c=0;c<N;c++) pos2[L[r2][c]]=c;
  int sig[20];
  for(int c=0;c<N;c++) sig[c]=pos2[L[r1][c]];
  int vis[20]; memset(vis,0,sizeof(vis));
  int cyc[20][20], cl[20], ncyc=0;
  for(int s=0;s<N;s++) if(!vis[s]){ int k=0,c=s; do{vis[c]=1;cyc[ncyc][k++]=c;c=sig[c];}while(c!=s&&k<N); cl[ncyc]=k; ncyc++; }
  int k=0;
  if(ri(100)<55){ int i=ri(ncyc); for(int j=0;j<cl[i];j++) cols[k++]=cyc[i][j]; }
  else { for(int i=0;i<ncyc;i++) if(ri(2)) for(int j=0;j<cl[i];j++) cols[k++]=cyc[i][j];
         if(k==0){int i=ri(ncyc); for(int j=0;j<cl[i];j++) cols[k++]=cyc[i][j];} }
  for(int i=0;i<k;i++){int c=cols[i];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
  return 1;
}

int main(int argc,char**argv){
  N = atoi(argv[1]);
  const char*seedfile=argv[2];
  const char*out=argv[3];
  long iters=atol(argv[4]);
  double T0=atof(argv[5]), T1=atof(argv[6]);
  rs ^= (unsigned long long)(getpid())*1000003ULL + (unsigned long long)time(NULL);
  if(strcmp(seedfile,"-")==0){
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) L[r][c]=(r+c)%N;
  } else {
    FILE*f=fopen(seedfile,"r");
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"read err\n");return 1;}
    fclose(f);
  }
  int cur=score(); bestScore=-1; considerBest(out);
  fprintf(stderr,"start %d\n",cur);
  int cols[20];
  static int old[20][20];
  double T=T0, decay=pow(T1/T0,1.0/(double)iters);
  long sinceImp=0;
  for(long it=0;it<iters;it++){
    memcpy(old,L,sizeof(L));
    int isT = (ri(100)<50);
    int ok;
    if(isT){ transpose(); ok=genmove(cols); transpose(); } else ok=genmove(cols);
    if(!ok){ continue; }
    int ns=score();
    int d=ns-cur;
    if(d>=0 || rd()<exp((double)d/T)){ cur=ns; if(ns>bestScore){bestScore=ns;memcpy(best,L,sizeof(L));saveBest(out);fprintf(stderr,"best %d at %ld\n",ns,it);} sinceImp=0; }
    else { memcpy(L,old,sizeof(L)); sinceImp++; }
    T*=decay;
    /* restart from best if stuck */
    if(sinceImp>200000 && T<0.5){ memcpy(L,best,sizeof(L)); cur=bestScore; sinceImp=0; T=T0*0.35; }
  }
  fprintf(stderr,"final best %d\n",bestScore);
  saveBest(out);
  return 0;
}

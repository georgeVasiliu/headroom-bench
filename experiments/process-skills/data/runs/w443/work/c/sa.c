#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
typedef struct { int a[N][N]; } LS;
static int pos[N];
static int pairscore(LS*L,int r,int r2){
  int t=0;
  for(int c=0;c<N;c++) pos[L->a[r][c]]=c;
  for(int c=0;c<N;c++){
    int x=L->a[r][c], y=L->a[r2][c];
    if(L->a[r2][pos[y]]==x && pos[y]>c) t++;
  }
  return t;
}
static int scoreLS(LS *L){
  int tot=0;
  for(int r=0;r<N;r++)for(int r2=r+1;r2<N;r2++) tot+=pairscore(L,r,r2);
  return tot;
}
static void printLS(LS*L,const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++) fprintf(f,"%d%c",L->a[r][c], c==N-1?'\n':' ');}
  fclose(f);
}
static void readLS(LS*L,const char*fn){
  FILE*f=fopen(fn,"r");
  for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L->a[r][c])!=1){fprintf(stderr,"read err\n");exit(1);}
  fclose(f);
}
static unsigned long long rs;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned long long)n);}
static inline double rndd(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}

static LS L,best;
static int S[N][N]; /* S[r][r2] r<r2 */
static int tot;

static void recompute(){
  tot=0;
  for(int r=0;r<N;r++)for(int r2=r+1;r2<N;r2++){S[r][r2]=pairscore(&L,r,r2);tot+=S[r][r2];}
}

/* one move: random row pair, random cycle of the permutation */
static int trymove(double T){
  int r1=rndi(N), r2=rndi(N); if(r1==r2) return 0;
  int p[N],seen[N],cyc[N];
  for(int c=0;c<N;c++) pos[L.a[r1][c]]=c;   /* pos in row r1 */
  for(int c=0;c<N;c++) p[c]=pos[L.a[r2][c]]; /* p[c]= col in row1 holding value L[r2][c] */
  /* cycles of p on columns */
  memset(seen,0,sizeof(seen));
  int ncyc=0; int cycstart[N],cyclen[N];
  for(int c=0;c<N;c++) if(!seen[c]){ int k=0,u=c; while(!seen[u]){seen[u]=1;cyc[u]=k++;u=p[u];} cycstart[ncyc]=c;cyclen[ncyc]=k;ncyc++; }
  /* choose a random cycle with len>=2 */
  int cand[N],nc=0;
  for(int i=0;i<ncyc;i++) if(cyclen[i]>=2) cand[nc++]=i;
  if(!nc) return 0;
  int ci=cand[rndi(nc)];
  /* collect cycle columns */
  int cols[N],k=0,u=cycstart[ci]; do{cols[k++]=u;u=p[u];}while(u!=cycstart[ci]);
  /* old pair scores affected */
  int oldsum=0; 
  int rlo=r1<r2?r1:r2, rhi=r1<r2?r2:r1;
  oldsum+=S[rlo][rhi];
  for(int x=0;x<N;x++){ if(x==r1||x==r2)continue; if(x<r1) oldsum+=S[x][r1]; else oldsum+=S[r1][x]; if(x<r2) oldsum+=S[x][r2]; else oldsum+=S[r2][x]; }
  /* apply swap */
  for(int i=0;i<k;i++){int c=cols[i]; int t=L.a[r1][c];L.a[r1][c]=L.a[r2][c];L.a[r2][c]=t;}
  int newsum=0;
  newsum+=pairscore(&L,rlo,rhi);
  for(int x=0;x<N;x++){ if(x==r1||x==r2)continue; newsum+=pairscore(&L,x<r1?x:r1, x<r1?r1:x); newsum+=pairscore(&L,x<r2?x:r2, x<r2?r2:x); }
  int delta=newsum-oldsum;
  if(delta>=0 || rndd()<exp((double)delta/T)){
    /* commit scores */
    S[rlo][rhi]=pairscore(&L,rlo,rhi);
    for(int x=0;x<N;x++){ if(x==r1||x==r2)continue; S[x<r1?x:r1][x<r1?r1:x]=pairscore(&L,x<r1?x:r1,x<r1?r1:x); S[x<r2?x:r2][x<r2?r2:x]=pairscore(&L,x<r2?x:r2,x<r2?r2:x); }
    tot+=delta;
    return delta;
  } else {
    for(int i=0;i<k;i++){int c=cols[i]; int t=L.a[r1][c];L.a[r1][c]=L.a[r2][c];L.a[r2][c]=t;}
    return 0;
  }
}

int main(int argc,char**argv){
  const char*init=argv[1]; long iters=atol(argv[2]); rs=strtoull(argv[3],0,10); const char*out=argv[4];
  double T0=atof(argv[5]), T1=atof(argv[6]);
  readLS(&L,init);
  recompute();
  best=L; int bests=tot;
  printf("start %d\n",tot); fflush(stdout);
  long stage=iters/40; if(stage<1000)stage=1000;
  for(long it=0;it<iters;it++){
    double frac=(double)(it%stage)/(double)stage;
    double T=T0*pow(T1/T0,frac);
    trymove(T);
    if(tot>bests){bests=tot;best=L;printLS(&best,out);printf("it %ld best %d\n",it,bests);fflush(stdout);}
  }
  printf("final %d best %d\n",tot,bests);
  printLS(&best,out);
  return 0;
}

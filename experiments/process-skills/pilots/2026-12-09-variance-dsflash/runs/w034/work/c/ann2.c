#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define RMAX 40
#define K 15
static int N;
static unsigned char M[RMAX][K];
static unsigned char cnt[105][9];
static int score;
typedef struct { short t; unsigned char c1,w1,wv; } Ent;
static Ent ent[K][14];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xrand(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xrand()%(unsigned)n); }
static inline int apply(int r,int c,int newv){
  int old=M[r][c]; int delta=0; const Ent*e=ent[c];
  for(int k=0;k<K-1;k++){
    int t=e[k].t; int base=e[k].w1*M[r][e[k].c1];
    int co=base+e[k].wv*old, cn=base+e[k].wv*newv;
    unsigned char*cc=cnt[t];
    if(--cc[co]==0)delta--; if(cc[cn]++==0)delta++;
  }
  M[r][c]=newv; score+=delta; return delta;
}
int main(int argc,char**argv){
  N=atoi(argv[1]); long seed=atol(argv[2]); double secs=atof(argv[3]); int L=atoi(argv[4]);
  rs=88172645463325252ULL^(unsigned long long)(seed*2654435761u+777);
  int idx=0;
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++){}
  int tn=0; int TT[105][2];
  for(int i=0;i<K;i++)for(int j=i+1;j<K;j++){TT[tn][0]=i;TT[tn][1]=j;tn++;}
  for(int c=0;c<K;c++){int n=0;for(int t=0;t<tn;t++){int p=-1;for(int q=0;q<2;q++)if(TT[t][q]==c)p=q;if(p<0)continue;
    Ent e; e.t=t; if(p==0){e.c1=TT[t][1];e.w1=3;e.wv=1;}else{e.c1=TT[t][0];e.w1=1;e.wv=3;} ent[c][n++]=e;}
    if(n!=K-1){fprintf(stderr,"bad\n");return 1;}}
  for(int r=0;r<N;r++)for(int c=0;c<K;c++)M[r][c]=rnd(3);
  memset(cnt,0,sizeof cnt); score=0;
  for(int t=0;t<tn;t++)for(int r=0;r<N;r++){int code=3*M[r][TT[t][0]]+M[r][TT[t][1]]; if(cnt[t][code]++==0)score++;}
  int best=score;
  int*hist=malloc(sizeof(int)*L); for(int i=0;i<L;i++)hist[i]=score;
  clock_t st=clock(); int v=0; long long step=0;
  while(1){ if((step&1023)==0){ if((double)(clock()-st)/CLOCKS_PER_SEC>secs)break;}
    int r=rnd(N),c=rnd(K),old=M[r][c]; int nv=old+1+rnd(2); if(nv>2)nv-=3;
    int before=score; apply(r,c,nv);
    if(!(score>=before||score>=hist[v]))apply(r,c,old);
    if(score>hist[v])hist[v]=score;
    if(score>best)best=score;
    v++; if(v==L)v=0; step++; }
  printf("%d %d\n",N,best);
  return 0;
}

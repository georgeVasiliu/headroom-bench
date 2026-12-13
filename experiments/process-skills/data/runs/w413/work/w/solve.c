#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC 2209
typedef unsigned long long u64;
u64 rm[64];
int pcnt=0;
int pcell[40000][7];
int *cellp[NC]; int cellpc[NC];
int nshapes=0; int shapes[8][7][2];
int chosen[40000]; int nchosen=0;
int skipc[8]; int nskip=0;
long long nodes=0, limit_nodes=0; double t0;
int solved=0;
int cmpint(const void*a,const void*b){return (*(int*)a)-(*(int*)b);}
static inline int canplace(int p){
  for(int i=0;i<7;i++){int c=pcell[p][i]; if(rm[c/N]>>(c%N)&1) return 0;}
  return 1;
}
static inline void doplace(int p){
  for(int i=0;i<7;i++){int c=pcell[p][i]; rm[c/N]|=1ULL<<(c%N);}
}
static inline void undoplace(int p){
  for(int i=0;i<7;i++){int c=pcell[p][i]; rm[c/N]&=~(1ULL<<(c%N));}
}
int rndstate=12345;
static inline int rnd(){rndstate=rndstate*1103515245+12345; return (rndstate>>16)&0x7fff;}
void dfs(int pos,int left){
  if(solved) return;
  nodes++;
  if((nodes&0xFFFFF)==0){ if(limit_nodes&&nodes>limit_nodes) return; }
  while(pos<NC && (rm[pos/N]>>(pos%N)&1)) pos++;
  if(pos>=NC){ solved=1; return; }
  int c=pos; int n=cellpc[c];
  // gather feasible
  int buf[200],nb=0;
  for(int i=0;i<n;i++){int p=cellp[c][i]; if(canplace(p)) buf[nb++]=p;}
  // random shuffle
  for(int i=nb-1;i>0;i--){int j=rnd()%(i+1); int t=buf[i];buf[i]=buf[j];buf[j]=t;}
  for(int i=0;i<nb;i++){
    int p=buf[i];
    doplace(p); chosen[nchosen++]=p;
    dfs(pos+1,left);
    if(solved) return;
    nchosen--; undoplace(p);
    if(limit_nodes&&nodes>limit_nodes) return;
  }
  if(left>0){
    rm[c/N]|=1ULL<<(c%N); skipc[nskip++]=c;
    dfs(pos+1,left-1);
    if(solved) return;
    nskip--; rm[c/N]&=~(1ULL<<(c%N));
  }
}
int main(int argc,char**argv){
  int TL = argc>1?atoi(argv[1]):20;
  long long nodecap = argc>2?atoll(argv[2]):0;
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  int cand[16][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){cand[nc][i][0]=cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    for(int i=0;i<7;i++){cand[nc][i][0]=-cur[i][0];cand[nc][i][1]=cur[i][1];} nc++;
    int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
  }
  for(int c=0;c<nc;c++){
    int mnx=99,mny=99; for(int i=0;i<7;i++){if(cand[c][i][0]<mnx)mnx=cand[c][i][0];if(cand[c][i][1]<mny)mny=cand[c][i][1];}
    int a[7]; for(int i=0;i<7;i++)a[i]=(cand[c][i][0]-mnx)*100+(cand[c][i][1]-mny);
    int key[7]; memcpy(key,a,sizeof(a)); qsort(key,7,sizeof(int),cmpint);
    int dup=0;
    for(int s=0;s<nshapes&&!dup;s++){int b[7];for(int i=0;i<7;i++)b[i]=shapes[s][i][0]*100+shapes[s][i][1];qsort(b,7,sizeof(int),cmpint);int eq=1;for(int i=0;i<7;i++)if(a[i]!=b[i])eq=0;if(eq)dup=1;}
    if(dup)continue;
    for(int i=0;i<7;i++){shapes[nshapes][i][0]=cand[c][i][0]-mnx;shapes[nshapes][i][1]=cand[c][i][1]-mny;}
    nshapes++;
  }
  for(int s=0;s<nshapes;s++){
    int w=0,h=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int dy=0;dy+h<N;dy++)for(int dx=0;dx+w<N;dx++){
      for(int i=0;i<7;i++) pcell[pcnt][i]=(dy+shapes[s][i][1])*N+(dx+shapes[s][i][0]);
      pcnt++;
    }
  }
  for(int i=0;i<NC;i++){cellp[i]=malloc(sizeof(int)*64);cellpc[i]=0;}
  for(int p=0;p<pcnt;p++)for(int i=0;i<7;i++){int c=pcell[p][i];cellp[c][cellpc[c]++]=p;}
  t0=(double)clock()/CLOCKS_PER_SEC;
  dfs(0,4);
  double el=(double)clock()/CLOCKS_PER_SEC-t0;
  fprintf(stderr,"solved=%d nodes=%lld time=%.2f\n",solved,nodes,el);
  if(solved){
    printf("%d\n",nchosen);
    for(int i=0;i<nchosen;i++){int p=chosen[i];for(int j=0;j<7;j++){printf("%d %d",pcell[p][j]%N,pcell[p][j]/N);printf(j<6?" ":"\n");}}
    fprintf(stderr,"skipped:"); for(int i=0;i<nskip;i++)fprintf(stderr," (%d,%d)",skipc[i]%N,skipc[i]/N); fprintf(stderr,"\n");
  }
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 47
#define NC (N*N)
#define MAXROWS 20000
#define MAXNODES (NC + MAXROWS*7 + 10)

static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

int ori[8][7][2];
int nOr=0;

int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],ROWID[MAXNODES],S[NC+1];
int nn, root=0;

int rowCells[MAXROWS][7];
int nRows=0;
int rowOrder[MAXROWS];

int solRows[400]; int nsol=0;

long long nodes=0, nodeLimit=100000000LL;
int aborted=0;

static unsigned long long rngs;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }

void addRow(int *cells,int rid){
  int first=-1;
  for(int i=0;i<7;i++){
    int c=cells[i];
    int node=nn++;
    COL[node]=c; ROWID[node]=rid;
    int h=c+1;
    U[node]=U[h]; D[node]=h; D[U[h]]=node; U[h]=node; S[c]++;
    if(i==0){ L[node]=node; R[node]=node; first=node; }
    else { L[node]=L[first]; R[node]=first; R[L[first]]=node; L[first]=node; }
  }
}

void cover(int c){
  int h=c+1;
  R[L[h]]=R[h]; L[R[h]]=L[h];
  for(int i=D[h]; i!=h; i=D[i]){
    for(int j=R[i]; j!=i; j=R[j]){
      U[D[j]]=U[j]; D[U[j]]=D[j]; S[COL[j]]--;
    }
  }
}
void uncover(int c){
  int h=c+1;
  for(int i=U[h]; i!=h; i=U[i]){
    for(int j=L[i]; j!=i; j=L[j]){
      S[COL[j]]++;
      U[D[j]]=j; D[U[j]]=j;
    }
  }
  R[L[h]]=h; L[R[h]]=h;
}

int search(int budget){
  if(aborted) return 0;
  nodes++;
  if((nodes & 0xFFFFF)==0 && nodes>nodeLimit){ aborted=1; return 0; }
  if(R[root]==root) return 1;
  int best=-1,bestS=1000000;
  for(int h=R[root]; h!=root; h=R[h]){
    int c=h-1;
    int s=S[c];
    if(s<bestS){ bestS=s; best=c; if(s<=1) break; }
  }
  if(bestS==0){
    if(budget==0) return 0;
    cover(best);
    if(search(budget-1)) return 1;
    uncover(best);
    return 0;
  }
  int h=best+1;
  for(int i=D[h]; i!=h; ){
    int nxt=D[i];
    for(int j=R[i]; j!=i; j=R[j]) cover(COL[j]);
    cover(COL[i]);
    solRows[nsol++]=ROWID[i];
    if(search(budget)) return 1;
    nsol--;
    for(int j=L[i]; j!=i; j=L[j]) uncover(COL[j]);
    uncover(COL[i]);
    i=nxt;
  }
  if(budget>0){
    cover(best);
    if(search(budget-1)) return 1;
    uncover(best);
  }
  return 0;
}

int main(int argc,char**argv){
  int budget = argc>1? atoi(argv[1]) : 4;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
  nodeLimit = argc>3? atoll(argv[3]) : 100000000LL;
  const char*out = argc>4? argv[4] : "sol.txt";
  rngs = seed*2862933555777941757ULL + 3037000493ULL;
  if(!rngs) rngs=88172645463325252ULL;
  for(int i=0;i<20;i++) rnd();

  /* generate orientations */
  int base[7][2];
  for(int i=0;i<7;i++){base[i][0]=PX[i];base[i][1]=PY[i];}
  int cur[7][2];
  memcpy(cur,base,sizeof(cur));
  for(int t=0;t<4;t++){
    for(int s=0;s<2;s++){
      int tmp[7][2];
      for(int i=0;i<7;i++){ tmp[i][0]= s? -cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=99,my=99;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      for(int i=0;i<7;i++){ tmp[i][0]-=mx; tmp[i][1]-=my; }
      /* dedupe */
      int dup=0;
      for(int k=0;k<nOr&&!dup;k++){
        int same=1;
        for(int a=0;a<7&&same;a++){ int f=0; for(int b=0;b<7;b++) if(ori[k][b][0]==tmp[a][0]&&ori[k][b][1]==tmp[a][1]){f=1;break;} if(!f)same=0; }
        if(same)dup=1;
      }
      if(!dup){ for(int i=0;i<7;i++){ori[nOr][i][0]=tmp[i][0];ori[nOr][i][1]=tmp[i][1];} nOr++; }
    }
    /* rotate */
    int rot[7][2];
    for(int i=0;i<7;i++){ rot[i][0]=cur[i][1]; rot[i][1]=-cur[i][0]; }
    int mx=99,my=99;
    for(int i=0;i<7;i++){ if(rot[i][0]<mx)mx=rot[i][0]; if(rot[i][1]<my)my=rot[i][1]; }
    for(int i=0;i<7;i++){ rot[i][0]-=mx; rot[i][1]-=my; }
    memcpy(cur,rot,sizeof(rot));
  }
  fprintf(stderr,"orientations: %d\n",nOr);

  /* generate placements */
  for(int o=0;o<nOr;o++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(ori[o][i][0]>w)w=ori[o][i][0]; if(ori[o][i][1]>h)h=ori[o][i][1]; }
    for(int ty=0;ty+h<N;ty++) for(int tx=0;tx+w<N;tx++){
      if(nRows>=MAXROWS){fprintf(stderr,"too many rows\n");return 1;}
      for(int i=0;i<7;i++){
        int x=tx+ori[o][i][0], y=ty+ori[o][i][1];
        rowCells[nRows][i]=y*N+x;
      }
      nRows++;
    }
  }
  fprintf(stderr,"placements: %d\n",nRows);

  /* init header */
  nn=0;
  for(int c=0;c<NC;c++){ S[c]=0; }
  /* header node for column c is index c+1 ; create them in random order */
  int *colOrder=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++) colOrder[c]=c;
  for(int i=NC-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=colOrder[i];colOrder[i]=colOrder[j];colOrder[j]=t; }
  nn=NC+1;
  root=0;
  L[root]=root;R[root]=root;
  for(int k=0;k<NC;k++){
    int c=colOrder[k]; int h=c+1;
    COL[h]=c;
    U[h]=h;D[h]=h;
    /* insert before root (i.e. at tail) */
    int last=L[root];
    R[last]=h; L[h]=last; R[h]=root; L[root]=h;
  }
  for(int i=0;i<nRows;i++) rowOrder[i]=i;
  for(int i=nRows-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=rowOrder[i];rowOrder[i]=rowOrder[j];rowOrder[j]=t; }
  for(int i=0;i<nRows;i++) addRow(rowCells[rowOrder[i]], rowOrder[i]);
  fprintf(stderr,"nodes allocated: %d\n",nn);

  int ok=search(budget);
  fprintf(stderr,"result=%d nodes=%lld pieces=%d\n",ok,nodes,nsol);
  if(!ok) return 2;
  FILE*f=fopen(out,"w");
  if(!f){perror("open");return 1;}
  for(int i=0;i<nsol;i++){
    int r=solRows[i];
    for(int k=0;k<7;k++){
      int cell=rowCells[r][k];
      fprintf(f,"%d %d%c",cell%N,cell/N, k==6?'\n':' ');
    }
  }
  fclose(f);
  return 0;
}

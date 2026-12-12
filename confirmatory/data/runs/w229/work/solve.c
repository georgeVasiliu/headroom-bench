#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef NVAL
#define NVAL 47
#endif
#define N NVAL
#define NC (N*N)
#define MAXROWS 40000
#define MAXNODE (MAXROWS*9+NC+10)

static int L[MAXNODE],R[MAXNODE],U[MAXNODE],D[MAXNODE],COL[MAXNODE],SZ[NC+1];
static int rowid[MAXNODE];
static int cellrow[MAXROWS][7];
static int nrows=0;
static int root;
static int chosen[MAXROWS], nchosen;
static int maxholes;
static int bestpieces=-1;
static const char*outpath;
static int nodes=0;
static long long nodecount=0;
static double deadline;
static int timedout=0;
static int maxdepth=0;

static double now(void){ return (double)clock()/(double)CLOCKS_PER_SEC; }

void init_dlx(int ncols){
  for(int i=0;i<=ncols;i++){L[i]=(i==0)?ncols:i-1; R[i]=(i==ncols)?0:i+1; U[i]=D[i]=i; SZ[i]=0;}
  root=ncols; nodes=ncols+1;
}
void addrow(int*cols,int n,int rid){
  int first=nodes;
  for(int i=0;i<n;i++){
    int c=cols[i];
    int nd=nodes++;
    COL[nd]=c; rowid[nd]=rid;
    U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd; SZ[c]++;
    if(i==0){L[nd]=nd;R[nd]=nd;}
    else { L[nd]=L[first]; R[nd]=first; R[L[first]]=nd; L[first]=nd; }
  }
}
void coverCol(int c){
  L[R[c]]=L[c]; R[L[c]]=R[c];
  for(int i=D[c]; i!=c; i=D[i]){
    for(int j=R[i]; j!=i; j=R[j]){
      U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[COL[j]]--;
    }
  }
}
void uncoverCol(int c){
  for(int i=U[c]; i!=c; i=U[i]){
    for(int j=L[i]; j!=i; j=L[j]){
      SZ[COL[j]]++; U[D[j]]=j; D[U[j]]=j;
    }
  }
  L[R[c]]=c; R[L[c]]=c;
}

void record(void){
  if(nchosen>bestpieces){
    bestpieces=nchosen;
    FILE*f=fopen(outpath,"w");
    for(int i=0;i<nchosen;i++){
      int rid=chosen[i];
      for(int k=0;k<7;k++){int cell=cellrow[rid][k]; fprintf(f,"%s%d %d",k?" ":"",cell/N,cell%N);}
      fprintf(f,"\n");
    }
    fclose(f);
    fprintf(stderr,"new best %d pieces (holes=%d) at %.2fs nodes=%lld\n",bestpieces,NC-7*nchosen,now(),nodecount);
  }
}

void search(int holes){
  nodecount++; if(nchosen>maxdepth){maxdepth=nchosen; fprintf(stderr,"depth %d holes %d\n",nchosen,holes);}
  if((nodecount&1023)==0 && now()>deadline){ timedout=1; return; }
  int c=-1,best=1<<30;
  for(int j=R[root]; j!=root; j=R[j]) if(SZ[j]<best){best=SZ[j];c=j;if(best==0)break;}
  if(c<0){ record(); return; }
  if(best==0){
    if(holes==maxholes) return;
    coverCol(c); search(holes+1); uncoverCol(c); return;
  }
  /* bound: pieces + remaining/7 <= best -> prune */
  if(nchosen + (NC - 7*nchosen - holes)/7 <= bestpieces) return;
  for(int r=D[c]; r!=c; r=D[r]){
    chosen[nchosen++]=rowid[r];
    coverCol(c);
    for(int j=R[r]; j!=r; j=R[j]) coverCol(COL[j]);
    search(holes);
    for(int j=L[r]; j!=r; j=L[j]) uncoverCol(COL[j]);
    uncoverCol(c);
    nchosen--;
    if(timedout) return;
  }
  if(holes<maxholes){ coverCol(c); search(holes+1); uncoverCol(c); }
}

/* ---------- placement generation ---------- */
static int shapes[8][7][2]; static int nshapes=0;
static int pcells[8][7][2]; /* normalized shapes */

void norm(int s[7][2], int out[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(s[i][0]<mx)mx=s[i][0]; if(s[i][1]<my)my=s[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=s[i][0]-mx; out[i][1]=s[i][1]-my; }
  /* sort for comparison */
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
    if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
      int tx=out[i][0],ty=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=tx; out[j][1]=ty;
    }
  }
}
int same(int a[7][2],int b[7][2]){
  for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0;
  return 1;
}

int main(int argc,char**argv){
  maxholes=atoi(argv[1]);
  outpath=argv[2];
  double tl=atof(argv[3]);
  deadline=now()+tl;
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2], refl[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int m=0;m<2;m++){
      for(int i=0;i<7;i++){ refl[i][0]= m? -cur[i][0] : cur[i][0]; refl[i][1]=cur[i][1]; }
      int nz[7][2]; norm(refl,nz);
      int dup=0;
      for(int k=0;k<nshapes;k++) if(same(pcells[k],nz)) {dup=1;break;}
      if(!dup){ for(int i=0;i<7;i++){pcells[nshapes][i][0]=nz[i][0];pcells[nshapes][i][1]=nz[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){ cur[i][0]=tmp[i][0]; cur[i][1]=tmp[i][1]; }
  }
  fprintf(stderr,"nshapes=%d\n",nshapes);
  for(int s=0;s<nshapes;s++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){ if(pcells[s][i][0]>mw)mw=pcells[s][i][0]; if(pcells[s][i][1]>mh)mh=pcells[s][i][1]; }
    for(int dx=0;dx+mw<N;dx++) for(int dy=0;dy+mh<N;dy++){
      int cols[7];
      for(int i=0;i<7;i++) cols[i]=(pcells[s][i][0]+dx)*N + (pcells[s][i][1]+dy);
      /* sort cols ascending for canonical, dedupe placements across shapes */
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(cols[j]<cols[i]){int t=cols[i];cols[i]=cols[j];cols[j]=t;}
      for(int k=0;k<7;k++) cellrow[nrows][k]=cols[k];
      nrows++;
    }
  }
  fprintf(stderr,"nrows=%d\n",nrows);
  init_dlx(NC);
  for(int r=0;r<nrows;r++) addrow(cellrow[r],7,r);
  search(0);
  fprintf(stderr,"done best=%d timedout=%d nodes=%lld time=%.2f\n",bestpieces,timedout,nodecount,now());
  return 0;
}

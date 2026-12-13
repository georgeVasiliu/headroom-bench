#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXNODES 300000
#define MAXROWS 30000

static int L[MAXNODES],R[MAXNODES],U[MAXNODES],D[MAXNODES],COL[MAXNODES],SZ[NC+2];
static int rownode[MAXNODES];   /* which row a node belongs to */
static int root;
static int rem;                 /* remaining uncovered columns */
static int holesLeft;
static int chosen[MAXROWS]; static int nchosen;
static int found=0;
static long long nodes=0;
static long long nodelimit;
static double tlimit;
static struct timespec t0;

/* row data */
static int rowid[MAXROWS];          /* -1 = hole row */
static int rowcells[MAXROWS][7];

static double elapsed(){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-t0.tv_sec)+(t.tv_nsec-t0.tv_nsec)/1e9;
}

static void cover(int c){
  L[R[c]]=L[c]; R[L[c]]=R[c]; rem--;
  for(int i=D[c]; i!=c; i=D[i])
    for(int j=R[i]; j!=i; j=R[j]){
      U[D[j]]=U[j]; D[U[j]]=D[j]; SZ[COL[j]]--;
    }
}
static void uncover(int c){
  for(int i=U[c]; i!=c; i=U[i])
    for(int j=L[i]; j!=i; j=L[j]){
      U[D[j]]=j; D[U[j]]=j; SZ[COL[j]]++;
    }
  L[R[c]]=c; R[L[c]]=c; rem++;
}

static int solve(void){
  if(++nodes>nodelimit) return 0;
  if((nodes&1023)==0 && elapsed()>tlimit) { nodelimit=0; return 0; }
  if(nodelimit==0) return 0;
  if(R[root]==root){ found=1; return 1; }
  if(rem%7 > holesLeft) return 0;
  int c=-1,bestsz=1<<30;
  for(int j=R[root]; j!=root; j=R[j]){
    if(SZ[j]<bestsz){ bestsz=SZ[j]; c=j; if(bestsz<=1) break; }
  }
  if(c<0) return 0;
  cover(c);
  for(int r=D[c]; r!=c; r=D[r]){
    int rr = rownode[r];
    int ishole = (rowid[rr]==-1);
    if(ishole && holesLeft==0) continue;
    if(ishole) holesLeft--;
    for(int j=R[r]; j!=r; j=R[j]) cover(COL[j]);
    chosen[nchosen++]=rr;
    if(solve()) return 1;
    nchosen--;
    for(int j=L[r]; j!=r; j=L[j]) uncover(COL[j]);
    if(ishole) holesLeft++;
    if(found) return 1;
    if(nodelimit==0) break;
  }
  uncover(c);
  return 0;
}

int main(int argc,char**argv){
  double tl = (argc>1)? atof(argv[1]) : 30.0;
  nodelimit = (argc>2)? atoll(argv[2]) : 2000000000LL;
  tlimit = tl; clock_gettime(CLOCK_MONOTONIC,&t0);

  /* generate 8 orientations of piece */
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int nshapes=0;
  int cur[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int mir=0;mir<2;mir++){
      /* apply mirror on x if mir */
      for(int i=0;i<7;i++){ tmp[i][0]= mir? -cur[i][0] : cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=999,my=999;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      int norm[7][2];
      for(int i=0;i<7;i++){ norm[i][0]=tmp[i][0]-mx; norm[i][1]=tmp[i][1]-my; }
      /* sort cells */
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        if(norm[b][0]<norm[a][0]||(norm[b][0]==norm[a][0]&&norm[b][1]<norm[a][1])){
          int t0x=norm[a][0],t0y=norm[a][1];norm[a][0]=norm[b][0];norm[a][1]=norm[b][1];norm[b][0]=t0x;norm[b][1]=t0y;}
      }
      int dup=0;
      for(int s=0;s<nshapes;s++){ int eq=1; for(int i=0;i<7;i++) if(shapes[s][i][0]!=norm[i][0]||shapes[s][i][1]!=norm[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=norm[i][0];shapes[nshapes][i][1]=norm[i][1];} nshapes++; }
    }
    /* rotate 90: (x,y)->(y,-x) */
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
  fprintf(stderr,"nshapes=%d\n",nshapes);

  /* init DLX */
  for(int i=0;i<NC;i++){ L[i]=i-1; R[i]=i+1; U[i]=i; D[i]=i; SZ[i]=0; COL[i]=i; }
  L[0]=NC; R[NC-1]=NC; R[NC]=0; L[NC]=NC-1; root=NC; U[NC]=D[NC]=NC;
  int nn=NC+1;
  int nrows=0;
  /* piece rows */
  for(int s=0;s<nshapes;s++){
    int maxx=0,maxy=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>maxx)maxx=shapes[s][i][0]; if(shapes[s][i][1]>maxy)maxy=shapes[s][i][1]; }
    for(int dy=0; dy+maxy<N; dy++) for(int dx=0; dx+maxx<N; dx++){
      int ok=1;
      for(int i=0;i<7;i++){ rowcells[nrows][i]=(shapes[s][i][1]+dy)*N+(shapes[s][i][0]+dx); }
      if(!ok) continue;
      rowid[nrows]=s;
      /* create nodes */
      int first=nn;
      for(int i=0;i<7;i++){
        int c=rowcells[nrows][i];
        int nd=nn++;
        COL[nd]=c; SZ[c]++;
        /* insert at bottom of column */
        U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd;
        if(i==0){ L[nd]=nd; R[nd]=nd; }
        else { L[nd]=L[first]; R[nd]=first; R[L[first]]=nd; L[first]=nd; }
        rownode[nd]=nrows;
      }
      nrows++;
    }
  }
  int npiece=nrows;
  /* hole rows */
  for(int c=0;c<NC;c++){
    rowid[nrows]=-1;
    int nd=nn++;
    COL[nd]=c; SZ[c]++;
    U[nd]=U[c]; D[nd]=c; D[U[c]]=nd; U[c]=nd;
    L[nd]=nd; R[nd]=nd; rownode[nd]=nrows;
    nrows++;
  }
  fprintf(stderr,"rows=%d (pieces %d) nodes=%d\n",nrows,npiece,nn);
  rem=NC; holesLeft=(argc>3)?atoi(argv[3]):4; nchosen=0;
  int ok=solve();
  fprintf(stderr,"ok=%d nodes=%lld time=%.2f\n",ok,nodes,elapsed());
  if(!ok) return 1;
  FILE*f=fopen("/work/out.txt","w");
  int cnt=0;
  for(int i=0;i<nchosen;i++){
    int r=chosen[i];
    if(rowid[r]==-1) continue;
    cnt++;
    for(int j=0;j<7;j++){ int c=rowcells[r][j]; fprintf(f,"%d %d ", c%N, c/N); }
    fprintf(f,"\n");
  }
  fclose(f);
  fprintf(stderr,"pieces=%d\n",cnt);
  return 0;
}

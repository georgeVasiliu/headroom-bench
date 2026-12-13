// DLX exact-cover tiler for the heptomino, rectangle W x H, plus hole-tolerant mode.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define MAXR 200000
#define MAXC 5000
#define MAXN (MAXR*9)

static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

int W,H;
int NCOL; // = W*H + 1 (index 0 unused, columns 1..W*H)
int L[MAXN],R[MAXN],U[MAXN],D[MAXN],COL[MAXN],ROW[MAXN];
int S[MAXC];
int head;
int nnode;
int nrow;
int rowcell[MAXR][7];
int orient[8][7][2];
int norient;

int sel[MAXR], nsel;
int best_nsel;
int holes_max;
int best_holes;
int timeup;
clock_t t0;
double tlimit;

void init_dlx(int ncol){
  NCOL=ncol;
  head=0; nnode=ncol;
  L[0]=ncol; R[0]=1;
  for(int c=1;c<=ncol;c++){ L[c]=c-1; R[c]=c+1; U[c]=D[c]=c; COL[c]=c; S[c]=0; ROW[c]=-1;}
  R[ncol]=0;
  nrow=0;
}
int addcol_node(int col,int rowid,int prevnode,int first){
  nnode++;
  COL[nnode]=col; ROW[nnode]=rowid;
  // insert into column list (append at bottom)
  U[nnode]=U[col]; D[nnode]=col; D[U[col]]=nnode; U[col]=nnode;
  S[col]++;
  // insert into row list
  if(first) { L[nnode]=nnode; R[nnode]=nnode; }
  else { R[prevnode]=nnode; L[nnode]=prevnode; R[nnode]=first; L[first]=nnode; }
  return nnode;
}
void addrow(int rowid,int cells[7]){
  int first=-1,prev=-1;
  for(int i=0;i<7;i++){
    int col=cells[i]+1;
    int nd=addcol_node(col,rowid,prev,first<0?1:0);
    if(first<0) first=nd;
    prev=nd;
  }
}
void cover(int c){
  R[L[c]]=R[c]; L[R[c]]=L[c];
  for(int i=D[c];i!=c;i=D[i])
    for(int j=R[i];j!=i;j=R[j]){
      U[D[j]]=U[j]; D[U[j]]=D[j]; S[COL[j]]--;
    }
}
void uncover(int c){
  for(int i=U[c];i!=c;i=U[i])
    for(int j=L[i];j!=i;j=L[j]){
      S[COL[j]]++; D[U[j]]=j; U[D[j]]=j;
    }
  R[L[c]]=c; L[R[c]]=c;
}

int search(int k){
  if(timeup) return 0;
  if((k&1023)==0){ if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit){ timeup=1; return 0; } }
  if(R[head]==head){
    if(k>best_nsel){best_nsel=k; best_holes=0;}
    return 1;
  }
  // choose column with min S>0
  int c=-1, best=1<<30;
  for(int j=R[head];j!=head;j=R[j]){
    if(S[j]<best){best=S[j]; c=j; if(best==0) break;}
  }
  if(c<0) return 0;
  if(S[c]==0) return 0;
  cover(c);
  for(int i=D[c];i!=c;i=D[i]){
    sel[nsel++]=ROW[i];
    for(int j=R[i];j!=i;j=R[j]) cover(COL[j]);
    if(search(k+1)) return 1;
    for(int j=L[i];j!=i;j=L[j]) uncover(COL[j]);
    nsel--;
    if(timeup) break;
  }
  uncover(c);
  return 0;
}

int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]);
  tlimit = argc>3? atof(argv[3]) : 10.0;
  int nc=W*H;
  // generate orientations
  int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  norient=0;
  for(int t=0;t<4;t++){
    // rotate
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; cur[i][0]=y; cur[i][1]=-x;}
    for(int m=0;m<2;m++){
      int cells[7][2];
      for(int i=0;i<7;i++){cells[i][0]= cur[i][0]; cells[i][1]= m? -cur[i][1] : cur[i][1];}
      int mnx=1<<30,mny=1<<30,mxx=-(1<<30),mxy=-(1<<30);
      for(int i=0;i<7;i++){if(cells[i][0]<mnx)mnx=cells[i][0];if(cells[i][0]>mxx)mxx=cells[i][0];if(cells[i][1]<mny)mny=cells[i][1];if(cells[i][1]>mxy)mxy=cells[i][1];}
      int w=mxx-mnx+1,h=mxy-mny+1;
      // dedupe
      int dup=0;
      for(int o=0;o<norient;o++){
        int ok=1;
        for(int i=0;i<7;i++){ if(orient[o][i][0]!=cells[i][0]-mnx||orient[o][i][1]!=cells[i][1]-mny){ok=0;break;} }
        if(ok){dup=1;break;}
      }
      if(!dup){
        for(int i=0;i<7;i++){orient[norient][i][0]=cells[i][0]-mnx; orient[norient][i][1]=cells[i][1]-mny;}
        norient++;
      }
      (void)w;(void)h;
    }
  }
  fprintf(stderr,"orientations: %d\n",norient);
  init_dlx(nc);
  for(int o=0;o<norient;o++){
    int mxx=0,mxy=0;
    for(int i=0;i<7;i++){if(orient[o][i][0]>mxx)mxx=orient[o][i][0]; if(orient[o][i][1]>mxy)mxy=orient[o][i][1];}
    for(int dx=0;dx+mxx<W;dx++)for(int dy=0;dy+mxy<H;dy++){
      int cells[7];
      for(int i=0;i<7;i++){int x=orient[o][i][0]+dx, y=orient[o][i][1]+dy; cells[i]=y*W+x;}
      for(int i=0;i<7;i++) rowcell[nrow][i]=cells[i];
      addrow(nrow,cells);
      nrow++;
    }
  }
  fprintf(stderr,"rows: %d cols: %d\n",nrow,nc);
  nsel=0;best_nsel=0;
  t0=clock();
  int ok=search(0);
  double el=((double)(clock()-t0))/CLOCKS_PER_SEC;
  fprintf(stderr,"ok=%d pieces=%d time=%.2f\n",ok,best_nsel,el);
  if(ok){
    printf("%d\n",best_nsel);
    for(int i=0;i<best_nsel;i++){
      int r=sel[i];
      for(int j=0;j<7;j++) printf("%d %d ", rowcell[r][j]%W, rowcell[r][j]/W);
      printf("\n");
    }
  }
  return 0;
}

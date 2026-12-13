#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXNODE 200000
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}

static int L[MAXNODE],R[MAXNODE],U[MAXNODE],D[MAXNODE],C[MAXNODE],S[MAXNODE];
static int nn=0;
static int NCOL;
static int rowstart[20000];
static int NR=0;
static int rowcell[20000][7];

static void cover(int c){
  L[R[c]]=L[c]; R[L[c]]=R[c];
  for(int i=D[c];i!=c;i=D[i])
    for(int j=R[i];j!=i;j=R[j]){U[D[j]]=U[j];D[U[j]]=D[j];S[C[j]]--;}
}
static void uncover(int c){
  for(int i=U[c];i!=c;i=U[i])
    for(int j=L[i];j!=i;j=L[j]){S[C[j]]++;U[D[j]]=j;D[U[j]]=j;}
  L[R[c]]=c; R[L[c]]=c;
}
static int initdlx(int ncol,int nrow,int (*rows)[7]){
  NCOL=ncol; nn=ncol+1;
  for(int i=0;i<=ncol;i++){L[i]=i-1;R[i]=i+1;U[i]=i;D[i]=i;C[i]=i;S[i]=0;}
  L[0]=ncol;R[ncol]=0;
  NR=nrow;
  for(int r=0;r<nrow;r++){
    int first=-1;
    for(int k=0;k<7;k++){
      int col=rows[r][k]; rowcell[r][k]=col;
      int nd=nn++;
      C[nd]=col; S[col]++;
      U[nd]=U[col]; D[nd]=col; D[U[col]]=nd; U[col]=nd;
      if(first<0){ first=nd; L[nd]=nd; R[nd]=nd; }
      else { L[nd]=L[first]; R[nd]=first; R[L[first]]=nd; L[first]=nd; }
    }
  }
  return 0;
}
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int shapes[8][7][2]; static int nsh=0;
static void norm7(int c[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){
      int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}
}
static int same7(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int c[7][2]){
  int t[7][2]; memcpy(t,c,sizeof t); norm7(t);
  for(int i=0;i<nsh;i++) if(same7(shapes[i],t)) return;
  memcpy(shapes[nsh++],t,sizeof t);
}
static int rowsbuf[20000][7];
static int cellsbuf[20000][7];

static int greedy(int*holes){
  int hs=0;
  while(R[0]!=0){
    // find min column
    int best=-1,bests=1<<28;
    for(int c=R[0];c!=0;c=R[c]){ if(S[c]<bests){bests=S[c];best=c; if(bests==0)break;} }
    if(bests==0){ cover(best); hs++; continue; }
    // random row in column
    int cnt=0; static int cand[4000];
    for(int i=D[best];i!=best;i=D[i]) cand[cnt++]=i;
    int pick=cand[rnd(cnt)];
    cover(C[pick]);
    for(int j=R[pick];j!=pick;j=R[j]) cover(C[j]);
  }
  *holes=hs;
  return hs;
}

int main(int argc,char**argv){
  int mode=argc>1?atoi(argv[1]):0;
  double tl=argc>2?atof(argv[2]):5.0;
  unsigned long long seed=argc>3?strtoull(argv[3],0,10):1;
  rs^=seed*0x9E3779B97F4A7C15ULL; if(!rs)rs=999;
  int cur[7][2]; memcpy(cur,base,sizeof cur);
  for(int r=0;r<4;r++){
    int nxt[7][2];
    for(int i=0;i<7;i++){nxt[i][0]=cur[i][1];nxt[i][1]=-cur[i][0];}
    memcpy(cur,nxt,sizeof cur);
    addshape(cur);
    int mir[7][2];
    for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}
    addshape(mir);
  }
  int nr=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]+1>w)w=shapes[s][i][0]+1;if(shapes[s][i][1]+1>h)h=shapes[s][i][1]+1;}
    for(int ox=0;ox+w<=N;ox++)for(int oy=0;oy+h<=N;oy++){
      for(int i=0;i<7;i++) rowsbuf[nr][i]=(oy+shapes[s][i][1])*N+ox+shapes[s][i][0]+1;
      nr++;
    }
  }
  if(mode==0){
    // repeated greedy, report best
    clock_t t0=clock(); int it=0; int besth=1<<28;
    while(1){
      if((it&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tl) break;
      it++;
      initdlx(NC,nr,rowsbuf);
      int h; greedy(&h);
      if(h<besth){besth=h; fprintf(stderr,"it %d holes %d pieces %d\n",it,h,(NC-h)/7);}
    }
    fprintf(stderr,"best holes %d\n",besth);
  }
  return 0;
}

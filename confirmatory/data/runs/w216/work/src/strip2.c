#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int SH[8][7][2] = {
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
static int W,H,S,fullrow;
#define MAXPL 20000
static int npl;
static int pl_rel[MAXPL][7];
static int pl_abs[MAXPL][7];
static int pl_by[MAXPL],pl_bx[MAXPL];
static int bycell[80][8][80]; static int nbycell[80][8];
/* per row reachable state lists */
#define MAXST 400000
typedef struct { int st; int val; int pst; int pcs; } Ent; /* pcs: packed pieces (6 bits each) */
static Ent *rows[60]; static int nrows[60];
static int *lookup; static int *lookidx;
static int currow; static int curval;
static int outn;
static int outbuf[16];
static int outbest[16];
static int bestval;

static void dfs(int y,int o0,int o1,int o2,int o3,int cnt,int nplaced){
  if(o0==fullrow){
    int ns=(o1|(o2<<W)|(o3<<(2*W)));
    int val=curval+cnt;
    /* record */
    int idx=lookup[ns];
    if(idx<0){
      idx=nrows[y+1]++;
      rows[y+1][idx].st=ns; rows[y+1][idx].val=val;
      rows[y+1][idx].pst=currow;
      int pcs=0;
      for(int i=0;i<nplaced;i++) pcs|=(outbest[i]+1)<<(7*i);
      rows[y+1][idx].pcs=pcs;
      lookup[ns]=idx;
    } else if(val>rows[y+1][idx].val){
      rows[y+1][idx].val=val; rows[y+1][idx].pst=currow;
      int pcs=0; for(int i=0;i<nplaced;i++) pcs|=(outbest[i]+1)<<(7*i);
      rows[y+1][idx].pcs=pcs;
    }
    return;
  }
  int x=0; while(o0>>x&1)x++;
  /* leave empty */
  dfs(y,o0|(1<<x),o1,o2,o3,cnt,nplaced);
  for(int k=0;k<nbycell[y][x];k++){
    int p=bycell[y][x][k]; int ok=1; int tmp[4]={o0,o1,o2,o3};
    for(int t=0;t<7;t++){int c=pl_abs[p][t];int dy=c/W-y,dx=c%W; if(tmp[dy]>>dx&1){ok=0;break;} tmp[dy]|=1<<dx;}
    if(!ok)continue;
    outbest[nplaced]=p;
    dfs(y,tmp[0],tmp[1],tmp[2],tmp[3],cnt+1,nplaced+1);
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  S=1<<(3*W); fullrow=(1<<W)-1;
  npl=0; memset(nbycell,0,sizeof(nbycell));
  for(int s=0;s<8;s++)for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    int bad=0;
    for(int t=0;t<7;t++){int px=x+SH[s][t][0],py=y+SH[s][t][1]; if(px<0||px>=W||py<0||py>=H){bad=1;break;}}
    if(bad)continue;
    for(int i=0;i<7&&!bad;i++)for(int j=i+1;j<7;j++) if(SH[s][i][0]==SH[s][j][0]&&SH[s][i][1]==SH[s][j][1])bad=1;
    if(bad)continue;
    for(int t=0;t<7;t++){pl_rel[npl][t]=SH[s][t][1]*W+SH[s][t][0];pl_abs[npl][t]=(y+SH[s][t][1])*W+(x+SH[s][t][0]);}
    pl_by[npl]=y;pl_bx[npl]=x;
    for(int t=0;t<7;t++)if(SH[s][t][1]==0){int dx=x+SH[s][t][0];bycell[y][dx][nbycell[y][dx]++]=npl;}
    npl++;
  }
  for(int i=0;i<=H;i++){rows[i]=malloc(sizeof(Ent)*MAXST);nrows[i]=0;}
  lookup=malloc(sizeof(int)*S);
  for(int i=0;i<S;i++)lookup[i]=-1;
  rows[0][0].st=0;rows[0][0].val=0;rows[0][0].pst=-1;rows[0][0].pcs=0;nrows[0]=1;lookup[0]=0;
  for(int y=0;y<H;y++){
    for(int i=0;i<nrows[y];i++)lookup[rows[y][i].st]=-1;
    nrows[y+1]=0;
    for(int i=0;i<nrows[y];i++){
      currow=i; curval=rows[y][i].val;
      int st=rows[y][i].st;
      int o0=st&fullrow,o1=(st>>W)&fullrow,o2=(st>>(2*W))&fullrow;
      dfs(y,o0,o1,o2,0,0,0);
    }
    /* free row y? keep for reconstruction */
  }
  int bi=lookup[0]; /* final state 0 */
  printf("W=%d H=%d max=%d\n",W,H,bi>=0?rows[H][bi].val:-1);
  for(int i=0;i<=H;i++) if(nrows[i]>MAXST) printf("overflow\n");
  /* reconstruct */
  if(bi>=0){
    FILE*f=fopen("/work/strip_out.txt","w");
    int idx=bi,total=0;
    int seq[60][8]; int nseq[60];
    for(int y=H;y>0;y--){
      int pcs=rows[y][idx].pcs; int n=0;
      while(n<6){int p=((pcs>>(7*n))&127); if(p==0)break; seq[y][n]=p-1;n++;}
      nseq[y]=n; total+=n;
      idx=rows[y][idx].pst;
    }
    for(int y=1;y<=H;y++) for(int i=0;i<nseq[y];i++){
      int p=seq[y][i];
      for(int t=0;t<7;t++) fprintf(f,"%d %d ",pl_bx[p]+(pl_rel[p][t]%W),pl_by[p]+(pl_rel[p][t]/W));
      fprintf(f,"\n");
    }
    fclose(f);
    printf("total %d\n",total);
  }
  return 0;
}

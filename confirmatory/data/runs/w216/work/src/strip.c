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
#define MAXPL 6000
static int npl;
static int pl_rel[MAXPL][7];   /* dy*W+dx */
static int pl_by[MAXPL], pl_bx[MAXPL];
static int bycell[80][8][80]; static int nbycell[80][8];
static int *dp;
static const int NEG=-1000000;
static int dfs(int y,int o0,int o1,int o2,int o3,int cnt){
  if(o0==fullrow) return cnt + dp[(y+1)*S + (o1 | (o2<<W) | (o3<<(2*W)))];
  int x=0; while(o0>>x&1)x++;
  int best=dfs(y,o0|(1<<x),o1,o2,o3,cnt);
  for(int k=0;k<nbycell[y][x];k++){
    int p=bycell[y][x][k]; int ok=1; int tmp[4]={o0,o1,o2,o3};
    for(int t=0;t<7;t++){int c=pl_rel[p][t];int dy=c/W,dx=c%W; if(tmp[dy]>>dx&1){ok=0;break;} tmp[dy]|=1<<dx;}
    if(!ok)continue;
    int r=dfs(y,tmp[0],tmp[1],tmp[2],tmp[3],cnt+1);
    if(r>best)best=r;
  }
  return best;
}
static int recon(int y,int o0,int o1,int o2,int o3,int cnt,int*out,int*nout){
  if(o0==fullrow){
    int ns=(o1 | (o2<<W) | (o3<<(2*W)));
    *nout=0; return cnt + dp[(y+1)*S+ns];
  }
  int x=0; while(o0>>x&1)x++;
  int bv=recon(y,o0|(1<<x),o1,o2,o3,cnt,out,nout);
  int bestbuf[8],bestn=*nout; memcpy(bestbuf,out,sizeof(int)*(*nout));
  for(int k=0;k<nbycell[y][x];k++){
    int p=bycell[y][x][k];int ok=1;int tmp[4]={o0,o1,o2,o3};
    for(int t=0;t<7;t++){int c=pl_rel[p][t];int dy=c/W,dx=c%W;if(tmp[dy]>>dx&1){ok=0;break;}tmp[dy]|=1<<dx;}
    if(!ok)continue;
    int r=recon(y,tmp[0],tmp[1],tmp[2],tmp[3],cnt+1,out,nout);
    if(r>bv){ bv=r; bestn=*nout; memcpy(bestbuf,out,sizeof(int)*(*nout)); bestbuf[bestn++]=p;}
  }
  memcpy(out,bestbuf,sizeof(int)*bestn); *nout=bestn;
  return bv;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  S=1<<(3*W); fullrow=(1<<W)-1;
  dp=malloc(sizeof(int)*(size_t)(H+1)*S);
  for(size_t i=0;i<(size_t)(H+1)*S;i++)dp[i]=NEG;
  npl=0; memset(nbycell,0,sizeof(nbycell));
  for(int s=0;s<8;s++)for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    int bad=0;
    for(int t=0;t<7;t++){int px=x+SH[s][t][0],py=y+SH[s][t][1];
      if(px<0||px>=W||py<0||py>=H){bad=1;break;}}
    if(bad)continue;
    for(int i=0;i<7&&!bad;i++)for(int j=i+1;j<7;j++) if(SH[s][i][0]==SH[s][j][0]&&SH[s][i][1]==SH[s][j][1])bad=1;
    if(bad)continue;
    for(int t=0;t<7;t++)pl_rel[npl][t]=SH[s][t][1]*W+SH[s][t][0];
    pl_by[npl]=y; pl_bx[npl]=x;
    for(int t=0;t<7;t++)if(SH[s][t][1]==0){int dx=x+SH[s][t][0];bycell[y][dx][nbycell[y][dx]++]=npl;}
    npl++;
  }
  dp[H*S+0]=0;
  for(int y=H-1;y>=0;y--)
    for(int st=0;st<S;st++){
      int o0=st&fullrow,o1=(st>>W)&fullrow,o2=(st>>(2*W))&fullrow;
      dp[y*S+st]=dfs(y,o0,o1,o2,0,0);
    }
  printf("W=%d H=%d max=%d npl=%d\n",W,H,dp[0],npl);
  int st=0,y=0,total=0;
  FILE*f=fopen("/work/strip_out.txt","w");
  while(y<H){
    int o0=st&fullrow,o1=(st>>W)&fullrow,o2=(st>>(2*W))&fullrow;
    int buf[8],nb=0;
    recon(y,o0,o1,o2,0,0,buf,&nb);
    int occ[4]={o0,o1,o2,0};
    for(int i=0;i<nb;i++){
      int p=buf[i];
      for(int t=0;t<7;t++)fprintf(f,"%d %d ",pl_bx[p]+SH[0][0][0]*0+ (pl_rel[p][t]%W), pl_by[p]+(pl_rel[p][t]/W));
      fprintf(f,"\n"); total++;
      for(int t=0;t<7;t++){int c=pl_rel[p][t];occ[c/W]|=1<<(c%W);}
    }
    st=(occ[1]|(occ[2]<<W)|(occ[3]<<(2*W)));
    y++;
  }
  fclose(f);
  printf("total %d\n",total);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXP 330
static int offs[8][7][6][2];
static int grid[NC],pcell[MAXP][7],pn;
static int inAct[NC],actList[NC],actCount,nfreeAct,nfreeTot;
static int bestPn,basePn,bestDepth,choice[MAXP][3],bestChoice[MAXP][3];
static int stk[MAXP][7];
static long nodeCount,nodeLimit;
static int bestGrid[NC];static int bestScore=0;
static double tlimit=60;static clock_t t0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(void){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2];int nseen=0;int cur[7][2];memcpy(cur,P,sizeof P);
  for(int r=0;r<4;r++){for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=f?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)if(t[a][1]>t[b][1]||(t[a][1]==t[b][1]&&t[a][0]>t[b][0])){int u=t[a][0],v=t[a][1];t[a][0]=t[b][0];t[a][1]=t[b][1];t[b][0]=u;t[b][1]=v;}
      int d=0;
      for(int s=0;s<nseen;s++){int e=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){e=0;break;}if(e){d=1;break;}}
      if(!d){memcpy(seen[nseen],t,sizeof t);nseen++;}
    }
    int q[7][2];for(int i=0;i<7;i++){q[i][0]=cur[i][1];q[i][1]=-cur[i][0];}memcpy(cur,q,sizeof cur);}
  for(int o=0;o<nseen;o++)for(int k=0;k<7;k++){int t=0;
    for(int j=0;j<7;j++)if(j!=k){offs[o][k][t][0]=seen[o][j][0]-seen[o][k][0];offs[o][k][t][1]=seen[o][j][1]-seen[o][k][1];t++;}}
}
static void writeSol(const char*p,int*g){
  FILE*f=fopen(p,"w");if(!f)return;static int sn[NC];memset(sn,0,sizeof sn);
  for(int i=0;i<NC;i++)if(g[i]>0&&!sn[i]){int id=g[i];int cl[7],m=0;
    for(int j=0;j<NC;j++)if(g[j]==id){cl[m++]=j;sn[j]=1;}
    if(m!=7){fclose(f);return;}
    for(int j=0;j<7;j++)fprintf(f,"%d %d ",cl[j]%N,cl[j]/N);fprintf(f,"\n");}
  fclose(f);
}
static void upd(void){if(pn>bestScore){bestScore=pn;memcpy(bestGrid,grid,sizeof grid);writeSol("/work/sol_c.txt",bestGrid);fprintf(stderr,"t=%.1f best=%d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestScore);}}
static inline int fits(int o,int k,int c,int*cl){
  int x=c%N,y=c/N;cl[0]=c;
  for(int j=0;j<6;j++){int xx=x+offs[o][k][j][0],yy=y+offs[o][k][j][1];
    if(xx<0||xx>=N||yy<0||yy>=N)return 0;int cc=yy*N+xx;if(grid[cc])return 0;cl[j+1]=cc;}
  return 1;
}
static int candCnt(int c){int x=c%N,y=c/N,cnt=0;
  for(int o=0;o<8;o++)for(int k=0;k<7;k++){int ok=1;
    for(int j=0;j<6;j++){int xx=x+offs[o][k][j][0],yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}if(grid[yy*N+xx]){ok=0;break;}}
    if(ok)cnt++;}
  return cnt;}
static void dfs(void){
  if(nodeCount++>=nodeLimit)return;
  if(nfreeAct==0){if(pn>bestPn){bestPn=pn;bestDepth=pn-basePn;memcpy(bestChoice,choice,bestDepth*3*sizeof(int));}return;}
  int ub=nfreeTot/7; if(nfreeAct<ub)ub=nfreeAct;
  if(pn+ub<=bestPn)return;
  if(pn>bestPn){bestPn=pn;bestDepth=pn-basePn;memcpy(bestChoice,choice,bestDepth*3*sizeof(int));}
  int bc=9999,bestc=-1;
  for(int t=0;t<8;t++){int c=actList[rnd(actCount)];if(grid[c])continue;int q=candCnt(c);if(q<bc){bc=q;bestc=c;if(!q)break;}}
  if(bestc<0){for(int t=0;t<actCount;t++){int c=actList[t];if(!grid[c]){bestc=c;break;}}}
  if(bestc<0)return;
  int x=bestc%N,y=bestc/N;
  int cand[56][2],nc=0;
  for(int o=0;o<8;o++)for(int k=0;k<7;k++){int ok=1;
    for(int j=0;j<6;j++){int xx=x+offs[o][k][j][0],yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}if(grid[yy*N+xx]){ok=0;break;}}
    if(ok){cand[nc][0]=o;cand[nc][1]=k;nc++;}}
  for(int t=nc-1;t>0;t--){int r=rnd(t+1);int a=cand[t][0],b=cand[t][1];cand[t][0]=cand[r][0];cand[t][1]=cand[r][1];cand[r][0]=a;cand[r][1]=b;}
  for(int t=0;t<nc;t++){
    int o=cand[t][0],k=cand[t][1];int cl[7];cl[0]=bestc;
    for(int j=0;j<6;j++)cl[j+1]=(y+offs[o][k][j][1])*N+(x+offs[o][k][j][0]);
    int slot=pn,da=0;
    for(int j=0;j<7;j++){grid[cl[j]]=slot+1;pcell[slot][j]=cl[j];stk[slot][j]=cl[j];if(inAct[cl[j]])da++;}
    pn++;nfreeTot-=7;nfreeAct-=da;
    choice[pn-1-basePn][0]=o;choice[pn-1-basePn][1]=k;choice[pn-1-basePn][2]=bestc;
    dfs();
    for(int j=0;j<7;j++)grid[cl[j]]=0;
    pn--;nfreeTot+=7;nfreeAct+=da;
    if(nodeCount>=nodeLimit)return;
  }
  grid[bestc]=-1;nfreeTot--;nfreeAct--;
  dfs();
  grid[bestc]=0;nfreeTot++;nfreeAct++;
}
static void placeAt(int o,int k,int c){int cl[7];if(!fits(o,k,c,cl))return;int s=pn;
  for(int j=0;j<7;j++){grid[cl[j]]=s+1;pcell[s][j]=cl[j];}pn++;}
static int tryPlace(int c){int o0=rnd(8),k0=rnd(7),o=o0,k=k0,cl[7];
  do{if(fits(o,k,c,cl)){placeAt(o,k,c);return 1;}k++;if(k==7){k=0;o=(o+1)&7;}}while(!(o==o0&&k==k0));return 0;}
static void polish(void){int ch=1,g=0;while(ch&&g++<3){ch=0;int st=rnd(NC);
  for(int t=0;t<NC;t++){int c=(st+t)%NC;if(!grid[c]&&tryPlace(c))ch=1;}}}
int main(int argc,char**argv){
  t0=clock();tlimit=argc>1?atof(argv[1]):30;if(argc>2)rngs=strtoull(argv[2],0,10);
  build();
  for(int r=0;r<12;r++){memset(grid,0,sizeof grid);pn=0;
    int st=rnd(NC);
    for(int t=0;t<NC;t++){int c=(st+t)%NC;if(!grid[c])tryPlace(c);}
    polish();upd();}
  memcpy(grid,bestGrid,sizeof grid);pn=bestScore;
  long iter=0;int acc=0;
  while(1){
    if((iter&15)==0&&(double)(clock()-t0)/CLOCKS_PER_SEC>tlimit)break;
    iter++;
    int s=6+rnd(6);
    int cx,cy;
    if(rnd(10)<7){int h=-1;for(int t=0;t<40;t++){int c=rnd(NC);if(!grid[c]){h=c;break;}}
      if(h<0)h=rnd(NC);cx=h%N;cy=h/N;cx-=s/2;cy-=s/2;}
    else{cx=rnd(N-s+1);cy=rnd(N-s+1);}
    if(cx<0)cx=0;if(cy<0)cy=0;if(cx+s>N)cx=N-s;if(cy+s>N)cy=N-s;
    memset(inAct,0,sizeof inAct);
    for(int y=cy;y<cy+s;y++)for(int x=cx;x<cx+s;x++)inAct[y*N+x]=1;
    int saved[400][7];int nSaved=0;int oldTotal=pn;
    for(int y=cy;y<cy+s;y++)for(int x=cx;x<cx+s;x++){int c=y*N+x;
      if(grid[c]>0){int slot=grid[c]-1;
        if(nSaved<400){for(int j=0;j<7;j++)saved[nSaved][j]=pcell[slot][j];nSaved++;}
        for(int j=0;j<7;j++){int cc=pcell[slot][j];grid[cc]=0;inAct[cc]=1;}
        int last=pn-1;
        if(slot!=last){for(int j=0;j<7;j++){pcell[slot][j]=pcell[last][j];grid[pcell[slot][j]]=slot+1;}}
        pn--;}}
    actCount=0;nfreeAct=0;nfreeTot=0;
    for(int i=0;i<NC;i++){if(!grid[i])nfreeTot++;if(inAct[i]){actList[actCount++]=i;if(!grid[i])nfreeAct++;}}
    basePn=pn;bestPn=oldTotal-(rnd(2));bestDepth=0;nodeCount=0;nodeLimit=2500+rnd(2500);
    dfs();
    if(bestPn>basePn){while(pn>basePn){pn--;for(int j=0;j<7;j++)grid[pcell[pn][j]]=0;}
      for(int d=0;d<bestDepth;d++)placeAt(bestChoice[d][0],bestChoice[d][1],bestChoice[d][2]);}
    polish();
    if(pn<oldTotal){
      while(pn>basePn){pn--;for(int j=0;j<7;j++)grid[pcell[pn][j]]=0;}
      for(int q=0;q<nSaved;q++){int s2=pn;for(int j=0;j<7;j++){grid[saved[q][j]]=s2+1;pcell[s2][j]=saved[q][j];}pn++;}
    }else{acc++;upd();}
    if((iter&2047)==0)fprintf(stderr,"it=%ld t=%.1f pn=%d best=%d acc=%d\n",iter,(double)(clock()-t0)/CLOCKS_PER_SEC,pn,bestScore,acc);
  }
  fprintf(stderr,"done best=%d it=%ld acc=%d\n",bestScore,iter,acc);
  writeSol("/work/sol_c.txt",bestGrid);
  return 0;
}

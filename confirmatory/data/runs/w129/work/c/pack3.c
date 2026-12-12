#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 320

static int offs[8][7][6][2];
static int grid[NC];
static int pcell[MAXP][7];
static int pn, basePn, bestPn, bestDepth, nf;
static int choice[MAXP][3], bestChoice[MAXP][3];
static long nodeCount, nodeLimit;
static int flist[NC], fpos[NC];
static int bestGrid[NC]; static int bestScore=0;
static double tlimit=60.0; static clock_t t0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int nseen=0;
  int cur[7][2]; memcpy(cur,P,sizeof P);
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int tmp[7][2];
      for(int i=0;i<7;i++){ tmp[i][0]=refl?-cur[i][0]:cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      for(int i=0;i<7;i++){ tmp[i][0]-=mx; tmp[i][1]-=my; }
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(tmp[a][1]>tmp[b][1]||(tmp[a][1]==tmp[b][1]&&tmp[a][0]>tmp[b][0])){int u=tmp[a][0],v=tmp[a][1];tmp[a][0]=tmp[b][0];tmp[a][1]=tmp[b][1];tmp[b][0]=u;tmp[b][1]=v;}
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=tmp[i][0]||seen[s][i][1]!=tmp[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ memcpy(seen[nseen],tmp,sizeof tmp); nseen++; }
    }
    int nc2[7][2];
    for(int i=0;i<7;i++){ nc2[i][0]=cur[i][1]; nc2[i][1]=-cur[i][0]; }
    memcpy(cur,nc2,sizeof cur);
  }
  for(int o=0;o<nseen;o++) for(int k=0;k<7;k++){
    int t=0;
    for(int j=0;j<7;j++) if(j!=k){ offs[o][k][t][0]=seen[o][j][0]-seen[o][k][0]; offs[o][k][t][1]=seen[o][j][1]-seen[o][k][1]; t++; }
  }
}
static void writeSol(const char*path,int*g){
  FILE*f=fopen(path,"w"); if(!f)return;
  static int seen[NC]; memset(seen,0,sizeof seen);
  for(int i=0;i<NC;i++){
    if(g[i]>0 && !seen[i]){
      int id=g[i]; int cl[7],m=0;
      for(int j=0;j<NC;j++) if(g[j]==id){ cl[m++]=j; seen[j]=1; }
      if(m!=7){ fclose(f); return; }
      for(int j=0;j<7;j++) fprintf(f,"%d %d ",cl[j]%N,cl[j]/N);
      fprintf(f,"\n");
    }
  }
  fclose(f);
}
static void updateBest(void){
  if(pn>bestScore){ bestScore=pn; memcpy(bestGrid,grid,sizeof grid); writeSol("/work/sol_c.txt",bestGrid);
    fprintf(stderr,"[t=%.1f] best=%d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestScore); }
}
static inline void fadd(int c){ fpos[c]=nf; flist[nf++]=c; }
static inline void fdel(int c){ int k=fpos[c]; flist[k]=flist[nf-1]; fpos[flist[k]]=k; nf--; }

static int candCnt(int c){
  int x=c%N,y=c/N,cnt=0;
  for(int o=0;o<8;o++) for(int k=0;k<7;k++){
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}
      if(grid[yy*N+xx]!=0){ok=0;break;}
    }
    if(ok) cnt++;
  }
  return cnt;
}
static void dfs(void){
  if(nodeCount++>=nodeLimit) return;
  if(nf==0){ if(pn>bestPn){ bestPn=pn; bestDepth=pn-basePn; memcpy(bestChoice,choice,bestDepth*3*sizeof(int)); } return; }
  if(pn + nf/7 <= bestPn) return;
  if(pn>bestPn){ bestPn=pn; bestDepth=pn-basePn; memcpy(bestChoice,choice,bestDepth*3*sizeof(int)); }
  int c, bestc=-1, bc=1000;
  if(nf<=14){ for(int t=0;t<nf;t++){ int q=candCnt(flist[t]); if(q<bc){bc=q;bestc=t;} } c=flist[bestc]; }
  else { for(int t=0;t<12;t++){ int q=candCnt(flist[rnd(nf)]); if(q<bc){bc=q;bestc=t;} } c=flist[bestc]; }
  int x=c%N,y=c/N;
  int cand[56][2]; int nc=0;
  for(int o=0;o<8;o++) for(int k=0;k<7;k++){
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}
      if(grid[yy*N+xx]!=0){ok=0;break;}
    }
    if(ok){ cand[nc][0]=o; cand[nc][1]=k; nc++; }
  }
  for(int t=nc-1;t>0;t--){ int r=rnd(t+1); int a=cand[t][0],b=cand[t][1]; cand[t][0]=cand[r][0];cand[t][1]=cand[r][1]; cand[r][0]=a;cand[r][1]=b; }
  for(int t=0;t<nc;t++){
    int o=cand[t][0], k=cand[t][1];
    int cl[7]; cl[0]=c;
    for(int j=0;j<6;j++) cl[j+1]=(y+offs[o][k][j][1])*N + (x+offs[o][k][j][0]);
    int slot=pn;
    for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; }
    for(int j=1;j<7;j++) if(grid[cl[j]]==slot+1 && fpos[cl[j]]>=0 && fpos[cl[j]]<nf && flist[fpos[cl[j]]]==cl[j]) fdel(cl[j]);
    if(fpos[c]<nf && flist[fpos[c]]==c) fdel(c);
    pn++;
    choice[pn-1-basePn][0]=o; choice[pn-1-basePn][1]=k; choice[pn-1-basePn][2]=c;
    dfs();
    for(int j=0;j<7;j++){ grid[cl[j]]=0; }
    pn--;
    /* restore free list */
    fadd(c);
    for(int j=1;j<7;j++) fadd(cl[j]);
    if(nodeCount>=nodeLimit) return;
  }
  fdel(c); grid[c]=-1;
  dfs();
  grid[c]=0; fadd(c);
}
static void placeAt(int o,int k,int c){
  int x=c%N,y=c/N; int cl[7]; cl[0]=c;
  for(int j=0;j<6;j++) cl[j+1]=(y+offs[o][k][j][1])*N+(x+offs[o][k][j][0]);
  int slot=pn;
  for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; }
  pn++;
}
static void undoToBase(void){ while(pn>basePn){ pn--; for(int j=0;j<7;j++) grid[pcell[pn][j]]=0; } }
static int tryPlace(int c){
  int x=c%N,y=c/N;
  int o0=rnd(8),k0=rnd(7),o=o0,k=k0;
  do{
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}
      if(grid[yy*N+xx]!=0){ok=0;break;}
    }
    if(ok){ placeAt(o,k,c); return 1; }
    k++; if(k==7){k=0;o=(o+1)&7;}
  }while(!(o==o0&&k==k0));
  return 0;
}
static void polish(void){
  int changed=1,guard=0;
  while(changed&&guard++<4){
    changed=0; int start=rnd(NC);
    for(int t=0;t<NC;t++){ int c=(start+t)%NC; if(grid[c]==0&&tryPlace(c)) changed=1; }
  }
}
static void initGreedy(int mode){
  memset(grid,0,sizeof grid); pn=0;
  int order[NC]; for(int i=0;i<NC;i++) order[i]=i;
  if(mode==1){ for(int i=NC-1;i>0;i--){int r=rnd(i+1);int t=order[i];order[i]=order[r];order[r]=t;} }
  else if(mode==2){ for(int y=0;y<N;y++)for(int x=0;x<N;x++) order[y*N+x]= y*N + (y&1? N-1-x : x); }
  for(int t=0;t<NC;t++){ int c=order[t]; if(grid[c]==0) tryPlace(c); }
  polish();
}
int main(int argc,char**argv){
  t0=clock();
  tlimit=argc>1?atof(argv[1]):30.0;
  if(argc>2) rngs=strtoull(argv[2],0,10);
  build();
  int bestInit=0;
  for(int r=0;r<24;r++){ initGreedy(r%3); if(pn>bestInit){bestInit=pn; memcpy(bestGrid,grid,sizeof grid); bestScore=pn;} }
  memcpy(grid,bestGrid,sizeof grid); pn=bestScore;
  writeSol("/work/sol_c.txt",grid);
  fprintf(stderr,"init best=%d\n",bestScore);
  long iter=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    iter++;
    int s=6+rnd(6); if(iter%97==0) s=14+rnd(4);
    int x0=rnd(N-s+1),y0=rnd(N-s+1);
    int act[NC]; memset(act,0,sizeof act);
    for(int y=y0;y<y0+s;y++) for(int x=x0;x<x0+s;x++) act[y*N+x]=1;
    int saved[400][7]; int nSaved=0; int oldTotal=pn;
    for(int y=y0;y<y0+s;y++) for(int x=x0;x<x0+s;x++){
      int c=y*N+x;
      if(grid[c]>0){
        int slot=grid[c]-1;
        if(nSaved<400){ for(int j=0;j<7;j++) saved[nSaved][j]=pcell[slot][j]; nSaved++; }
        for(int j=0;j<7;j++){ int cc=pcell[slot][j]; grid[cc]=0; act[cc]=1; }
        int last=pn-1;
        if(slot!=last){ for(int j=0;j<7;j++){ pcell[slot][j]=pcell[last][j]; grid[pcell[slot][j]]=slot+1; } }
        pn--;
      }
    }
    nf=0;
    for(int i=0;i<NC;i++) if(act[i]&&grid[i]==0) fadd(i);
    basePn=pn; bestPn=pn; bestDepth=0; nodeCount=0;
    nodeLimit=6000+rnd(14000);
    dfs();
    if(bestPn>basePn){ undoToBase(); for(int d=0;d<bestDepth;d++) placeAt(bestChoice[d][0],bestChoice[d][1],bestChoice[d][2]); }
    polish();
    if(pn<oldTotal){
      undoToBase();
      for(int s2=0;s2<nSaved;s2++){ int slot=pn; for(int j=0;j<7;j++){ grid[saved[s2][j]]=slot+1; pcell[slot][j]=saved[s2][j]; } pn++; }
    } else updateBest();
    if((iter&255)==0) fprintf(stderr,"it=%ld t=%.1f pn=%d best=%d\n",iter,(double)(clock()-t0)/CLOCKS_PER_SEC,pn,bestScore);
  }
  fprintf(stderr,"done best=%d iters=%ld\n",bestScore,iter);
  writeSol("/work/sol_c.txt",bestGrid);
  return 0;
}

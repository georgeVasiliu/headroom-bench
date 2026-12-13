#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXP 330
static int shp[8][7][2]; static int nsh;
static int offs[8][7][6][2];
static int grid[NC]; static int pcell[MAXP][7]; static int pn;
static int bestGrid[NC]; static int bestScore=0;
static double tlimit=60.0; static clock_t t0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int nseen=0; int cur[7][2]; memcpy(cur,P,sizeof P);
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
  nsh=nseen; memcpy(shp,seen,sizeof shp);
  for(int o=0;o<nseen;o++) for(int k=0;k<7;k++){
    int t=0;
    for(int j=0;j<7;j++) if(j!=k){ offs[o][k][t][0]=shp[o][j][0]-shp[o][k][0]; offs[o][k][t][1]=shp[o][j][1]-shp[o][k][1]; t++; }
  }
}
/* ---- torus tiling of PW x PH ---- */
#define PW 7
#define PH 14
static int tgrid[PW*PH]; static int tsol[64][4]; static int tsn; static long tnodes, tlim=4000000;
static int tdfs(void){
  if(tnodes++>tlim) return -1;
  int i=0; while(i<PW*PH && tgrid[i]) i++;
  if(i>=PW*PH) return 1;
  int x=i%PW,y=i/PW;
  for(int o=0;o<nsh;o++) for(int k=0;k<7;k++){
    int cl[7]; cl[0]=i; int ok=1;
    for(int j=0;j<6;j++){
      int xx=((x+offs[o][k][j][0])%PW+PW)%PW, yy=((y+offs[o][k][j][1])%PH+PH)%PH;
      int cc=yy*PW+xx; if(tgrid[cc]){ok=0;break;} cl[j+1]=cc;
    }
    if(!ok) continue;
    for(int j=0;j<7;j++) tgrid[cl[j]]=1;
    int r=tdfs();
    if(r==1){ tsol[tsn][0]=o;tsol[tsn][1]=k;tsol[tsn][2]=x;tsol[tsn][3]=y;tsn++; return 1; }
    for(int j=0;j<7;j++) tgrid[cl[j]]=0;
    if(r==-1) return -1;
  }
  return 0;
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
static inline int fits(int o,int k,int c,int*cl){
  int x=c%N,y=c/N; cl[0]=c;
  for(int j=0;j<6;j++){
    int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
    if(xx<0||xx>=N||yy<0||yy>=N) return 0;
    int cc=yy*N+xx; if(grid[cc]!=0) return 0; cl[j+1]=cc;
  }
  return 1;
}
static void placeAt(int o,int k,int c){
  int cl[7]; if(!fits(o,k,c,cl)) return;
  int slot=pn; for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; } pn++;
}
static int tryPlace(int c){
  int o0=rnd(8),k0=rnd(7),o=o0,k=k0,cl[7];
  do{ if(fits(o,k,c,cl)){ int slot=pn; for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; } pn++; return 1; }
      k++; if(k==7){k=0;o=(o+1)&7;} }while(!(o==o0&&k==k0));
  return 0;
}
static void polish(void){
  int changed=1,guard=0;
  while(changed&&guard++<3){ changed=0; int st=rnd(NC);
    for(int t=0;t<NC;t++){ int c=(st+t)%NC; if(grid[c]==0&&tryPlace(c)) changed=1; } }
}
static int recCell[700][3]; static int recN; static int bestRec[700][3]; static int bestRecN;
static int cellBuf[NC];
static void undoRec(void){
  while(recN>0){ recN--; int o=recCell[recN][0],k=recCell[recN][1],c=recCell[recN][2];
    int cl[7]; cl[0]=c; int x=c%N,y=c/N;
    for(int j=0;j<6;j++) cl[j+1]=(y+offs[o][k][j][1])*N+(x+offs[o][k][j][0]);
    for(int j=0;j<7;j++) grid[cl[j]]=0; pn--; }
}
static void greedyRec(int mode){
  recN=0; int n=0;
  for(int i=0;i<NC;i++) if(grid[i]==0) cellBuf[n++]=i;
  if(mode==0){ for(int i=n-1;i>0;i--){int r=rnd(i+1);int t=cellBuf[i];cellBuf[i]=cellBuf[r];cellBuf[r]=t;} }
  for(int t=0;t<n;t++){
    int c=cellBuf[t]; if(grid[c]!=0) continue;
    int cl[7]; int o0=rnd(8),k0=rnd(7),o=o0,k=k0;
    do{ if(fits(o,k,c,cl)){ int slot=pn; for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; } pn++;
          recCell[recN][0]=o; recCell[recN][1]=k; recCell[recN][2]=c; recN++; break; }
        k++; if(k==7){k=0;o=(o+1)&7;} }while(!(o==o0&&k==k0));
  }
}
int main(int argc,char**argv){
  t0=clock(); tlimit=argc>1?atof(argv[1]):30.0;
  if(argc>2) rngs=strtoull(argv[2],0,10);
  build();
  memset(tgrid,0,sizeof tgrid); tsn=0; tnodes=0;
  int r=tdfs();
  fprintf(stderr,"torus tile r=%d pieces=%d\n",r,tsn);
  if(r!=1){ return 1; }
  /* lift with best shift */
  int bestShift=-1, bestCnt=-1;
  for(int sx=0;sx<PW;sx++) for(int sy=0;sy<PH;sy++){
    int cnt=0;
    for(int t=0;t<tsn;t++){
      int o=tsol[t][0],k=tsol[t][1],px=tsol[t][2],py=tsol[t][3];
      int ax=shp[o][k][0], ay=shp[o][k][1];
      for(int a=-2;a<=8;a++) for(int b=-2;b<=5;b++){
        int X=sx+7*a+px-ax, Y=sy+14*b+py-ay;
        int ok=1;
        for(int j=0;j<7;j++){ int xx=X+shp[o][j][0], yy=Y+shp[o][j][1]; if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;} }
        if(ok) cnt++;
      }
    }
    if(cnt>bestCnt){bestCnt=cnt;bestShift=sx*100+sy;}
  }
  int sx=bestShift/100, sy=bestShift%100;
  fprintf(stderr,"best shift %d,%d -> %d pieces\n",sx,sy,bestCnt);
  memset(grid,0,sizeof grid); pn=0;
  for(int t=0;t<tsn;t++){
    int o=tsol[t][0],k=tsol[t][1],px=tsol[t][2],py=tsol[t][3];
    int ax=shp[o][k][0], ay=shp[o][k][1];
    for(int a=-2;a<=8;a++) for(int b=-2;b<=5;b++){
      int X=sx+7*a+px-ax, Y=sy+14*b+py-ay;
      int ok=1;
      for(int j=0;j<7;j++){ int xx=X+shp[o][j][0], yy=Y+shp[o][j][1]; if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;} }
      if(ok) placeAt(o,k,Y*N+X);
    }
  }
  fprintf(stderr,"lifted %d\n",pn);
  polish(); updateBest();
  /* LNS */
  long iter=0;
  while(1){
    if((iter&31)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    iter++;
    int s=4+rnd(5);
    int x0=rnd(N-s+1),y0=rnd(N-s+1);
    int saved[400][7]; int nSaved=0; int oldTotal=pn;
    for(int y=y0;y<y0+s;y++) for(int x=x0;x<x0+s;x++){
      int c=y*N+x;
      if(grid[c]>0){
        int slot=grid[c]-1;
        if(nSaved<400){ for(int j=0;j<7;j++) saved[nSaved][j]=pcell[slot][j]; nSaved++; }
        for(int j=0;j<7;j++) grid[pcell[slot][j]]=0;
        int last=pn-1;
        if(slot!=last){ for(int j=0;j<7;j++){ pcell[slot][j]=pcell[last][j]; grid[pcell[slot][j]]=slot+1; } }
        pn--;
      }
    }
    int base=pn; int bestLocal=-1;
    for(int a=0;a<30;a++){ greedyRec(0);
      if(pn>bestLocal){ bestLocal=pn; bestRecN=recN; memcpy(bestRec,recCell,sizeof(int)*3*recN); }
      undoRec(); }
    for(int d=0;d<bestRecN;d++) placeAt(bestRec[d][0],bestRec[d][1],bestRec[d][2]);
    polish();
    if(pn<oldTotal){
      while(pn>base){ pn--; for(int j=0;j<7;j++) grid[pcell[pn][j]]=0; }
      for(int s2=0;s2<nSaved;s2++){ int slot=pn; for(int j=0;j<7;j++){ grid[saved[s2][j]]=slot+1; pcell[slot][j]=saved[s2][j]; } pn++; }
    } else updateBest();
    if((iter&1023)==0) fprintf(stderr,"it=%ld t=%.1f pn=%d best=%d\n",iter,(double)(clock()-t0)/CLOCKS_PER_SEC,pn,bestScore);
  }
  fprintf(stderr,"done best=%d iters=%ld\n",bestScore,iter);
  writeSol("/work/sol_c.txt",bestGrid);
  return 0;
}

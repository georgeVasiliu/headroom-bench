#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define MAXP 400
int W=N,H=N;
int PL[8][7][2], NO;
typedef struct { int x,y,o; int ny,nx2,ny2; uint64_t rm[4]; } Pc;
Pc *pc; int npc=0;
int *start,*cntp;
int occsl[N][N];
int sx[MAXP],sy[MAXP],so[MAXP]; char used[MAXP];
int nslots=0;
int bestn=-1;
int bsx[MAXP],bsy[MAXP],bso[MAXP]; char bsu[MAXP];
unsigned RNG=99991;
static inline unsigned rnd(){ RNG^=RNG<<13; RNG^=RNG>>17; RNG^=RNG<<5; return RNG; }
int rx[120],ry[120],ro[120]; int rbest,rnodes,rnodelim;
uint64_t occm[N]; uint64_t regm[N];
int Rx0,Rx1,Ry0,Ry1;

int cx[120],cy[120],co[120];
void rdfs(int pieces){
  if(++rnodes>rnodelim) return;
  if(pieces>rbest){ rbest=pieces; memcpy(rx,cx,4*pieces);memcpy(ry,cy,4*pieces);memcpy(ro,co,4*pieces);}
  int yy=-1,xx=0;
  for(int y=Ry0;y<=Ry1;y++){ uint64_t m=regm[y]&~occm[y]; if(m){yy=y;xx=__builtin_ctzll(m);break;} }
  if(yy<0){ if(pieces>rbest){ rbest=pieces; memcpy(rx,cx,4*pieces);memcpy(ry,cy,4*pieces);memcpy(ro,co,4*pieces);} return; }
  { int freecells=0; for(int y=Ry0;y<=Ry1;y++) freecells+=__builtin_popcountll(regm[y]&~occm[y]);
    if(pieces+freecells/7<=rbest) return; }
  int idx=yy*W+xx;
  int s=start[idx],e=start[idx]+cntp[idx]; int cnt=e-s;
  int buf[16];
  for(int i=0;i<cnt;i++)buf[i]=s+i;
  for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=buf[i];buf[i]=buf[j];buf[j]=t;}
  for(int ii=0;ii<cnt;ii++){
    Pc*p=&pc[buf[ii]];
    if(p->x<Rx0||p->y<Ry0||p->nx2>Rx1||p->ny2>Ry1) continue;
    int ok=1;
    for(int k=0;k<p->ny;k++) if(occm[p->y+k]&p->rm[k]){ok=0;break;}
    if(!ok)continue;
    for(int k=0;k<p->ny;k++) occm[p->y+k]|=p->rm[k];
    cx[pieces]=p->x;cy[pieces]=p->y;co[pieces]=p->o;
    rdfs(pieces+1);
    for(int k=0;k<p->ny;k++) occm[p->y+k]&=~p->rm[k];
    if(rnodes>rnodelim) return;
  }
}
void genOrient(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  int seen[8][7][2]; NO=0;
  for(int r=0;r<4;r++){
    if(r>0) for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]= f? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1];}
      int mx=100,my=100;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      int dup=0;
      for(int s=0;s<NO&&!dup;s++){int same=1;
        for(int i=0;i<7&&same;i++){int fnd=0;for(int j=0;j<7;j++) if(t[i][1]*8+t[i][0]==seen[s][j][1]*8+seen[s][j][0]) fnd=1; if(!fnd)same=0;}
        if(same)dup=1;}
      if(!dup){for(int i=0;i<7;i++){seen[NO][i][0]=t[i][0];seen[NO][i][1]=t[i][1];}NO++;}
    }
  }
  memcpy(PL,seen,sizeof(PL));
}
void buildPlacements(){
  genOrient();
  pc=malloc(sizeof(Pc)*8*N*N); start=malloc(4*N*N); cntp=malloc(4*N*N);
  npc=0;
  for(int o=0;o<NO;o++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(PL[o][i][0]>mw)mw=PL[o][i][0]; if(PL[o][i][1]>mh)mh=PL[o][i][1];}
    for(int oy=0;oy+mh<H;oy++)for(int ox=0;ox+mw<W;ox++){
      Pc*p=&pc[npc]; p->x=ox;p->y=oy;p->o=o;p->ny=mh+1;p->nx2=ox+mw;p->ny2=oy+mh;
      for(int k=0;k<4;k++)p->rm[k]=0;
      for(int i=0;i<7;i++){int x=ox+PL[o][i][0],y=oy+PL[o][i][1]; p->rm[y-oy]|=1ULL<<x;}
      npc++;
    }
  }
  for(int i=0;i<W*H;i++)cntp[i]=0;
  int*bidx=malloc(4*npc);
  for(int i=0;i<npc;i++){int m=1<<30;for(int k=0;k<pc[i].ny;k++){int cc=__builtin_ctzll(pc[i].rm[k]); int id=(pc[i].y+k)*W+cc; if(id<m)m=id;} bidx[i]=m;cntp[m]++;}
  int acc=0;for(int i=0;i<W*H;i++){start[i]=acc;acc+=cntp[i];}
  Pc*tmp=malloc(sizeof(Pc)*npc); int*pos=malloc(4*W*H);
  acc=0;for(int i=0;i<W*H;i++){pos[i]=acc;acc+=cntp[i];}
  for(int i=0;i<npc;i++)tmp[pos[bidx[i]]++]=pc[i];
  for(int i=0;i<npc;i++)pc[i]=tmp[i];
  free(tmp);free(bidx);free(pos);
}
int placeP(int x,int y,int o){
  uint64_t rm[4]={0,0,0,0}; int mh=0;
  for(int i=0;i<7;i++){int xx=x+PL[o][i][0],yy=y+PL[o][i][1]; if(yy-y>mh)mh=yy-y; rm[yy-y]|=1ULL<<xx;}
  for(int k=0;k<=mh;k++) if(occm[y+k]&rm[k]) return 0;
  for(int k=0;k<=mh;k++) occm[y+k]|=rm[k];
  int s=-1; for(int i=0;i<MAXP;i++) if(!used[i]){s=i;break;}
  if(s<0){ for(int k=0;k<=mh;k++) occm[y+k]&=~rm[k]; return 0; }
  used[s]=1; sx[s]=x;sy[s]=y;so[s]=o;
  for(int i=0;i<7;i++){int xx=x+PL[o][i][0],yy=y+PL[o][i][1]; occsl[yy][xx]=s;}
  nslots++;
  return 1;
}
void removeSlot(int s){
  if(!used[s])return;
  int x=sx[s],y=sy[s],o=so[s];
  for(int i=0;i<7;i++){int xx=x+PL[o][i][0],yy=y+PL[o][i][1]; occsl[yy][xx]=-1; occm[yy]&=~(1ULL<<xx);}
  used[s]=0; nslots--;
}
void writesol(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<MAXP;i++) if(used[i]){int o=so[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",sx[i]+PL[o][j][0],sy[i]+PL[o][j][1]);fprintf(f,"\n");}
  fclose(f);
}
void savebest(const char*path){
  bestn=nslots; memcpy(bsx,sx,sizeof(sx));memcpy(bsy,sy,sizeof(sy));memcpy(bso,so,sizeof(so));memcpy(bsu,used,sizeof(used));
  writesol(path);
}
void clearbest(){
  for(int y=0;y<H;y++)occm[y]=0;
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)occsl[i][j]=-1;
  for(int i=0;i<MAXP;i++)used[i]=0;
  nslots=0;
}
int main(int argc,char**argv){
  unsigned seed = argc>1?(unsigned)atoi(argv[1]):12345;
  double tlim = argc>2?atof(argv[2]):5.0;
  int nodelim = argc>3?atoi(argv[3]):20000;
  int winrad = argc>4?atoi(argv[4]):5;
  const char*out = argc>5?argv[5]:"/work/best_sol.txt";
  RNG=seed*2654435761u+1;
  buildPlacements();
  fprintf(stderr,"npc=%d NO=%d\n",npc,NO);
  // greedy init
  clearbest();
  for(int y=0;y<H;y++)for(int x=0;x<W;x++){
    if(occm[y]>>x&1) continue;
    int idx=y*W+x; int s=start[idx],e=start[idx]+cntp[idx]; int cnt=e-s; int buf[16];
    for(int i=0;i<cnt;i++)buf[i]=s+i;
    for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=buf[i];buf[i]=buf[j];buf[j]=t;}
    { int bb[16]; int nn=e-s; for(int i=0;i<nn;i++)bb[i]=s+i;
      for(int i=nn-1;i>0;i--){int j=rnd()%(i+1);int t=bb[i];bb[i]=bb[j];bb[j]=t;}
      for(int ii=0;ii<nn;ii++){ Pc*p=&pc[bb[ii]]; if(placeP(p->x,p->y,p->o))break; } }
  }
  savebest(out);
  fprintf(stderr,"init slots=%d uncovered=%d\n",nslots,N*N-nslots*7);
  clock_t t0=clock();
  long long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    iters++;
    int tx=-1,ty=-1;
    for(int tries=0;tries<300;tries++){ int x=rnd()%W,y=rnd()%H; if(!(occm[y]>>x&1)){tx=x;ty=y;break;} }
    if(tx<0){ tx=rnd()%W; ty=rnd()%H; }
    int rad = winrad + (int)(rnd()%3);
    int x0=tx-rad,x1=tx+rad,y0=ty-rad,y1=ty+rad;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=W)x1=W-1; if(y1>=H)y1=H-1;
    static char seen[MAXP];
    for(int i=0;i<MAXP;i++)seen[i]=0;
    int rem[120]; int nrem=0;
    int mnx=W,mxx=-1,mny=H,mxy=-1;
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
      int s=occsl[y][x];
      if(s>=0&&!seen[s]){seen[s]=1; rem[nrem++]=s;
        int px=sx[s],py=sy[s],o=so[s];
        for(int i=0;i<7;i++){int xx=px+PL[o][i][0],yy=py+PL[o][i][1]; if(xx<mnx)mnx=xx;if(xx>mxx)mxx=xx;if(yy<mny)mny=yy;if(yy>mxy)mxy=yy;}
      }
    }
    if(mnx>x0)mnx=x0; if(mxx<x1)mxx=x1; if(mny>y0)mny=y0; if(mxy<y1)mxy=y1;
    int savx[120],savy[120],savo[120];
    for(int i=0;i<nrem;i++){savx[i]=sx[rem[i]];savy[i]=sy[rem[i]];savo[i]=so[rem[i]];}
    int oldn=nslots;
    for(int i=0;i<nrem;i++) removeSlot(rem[i]);
    Rx0=mnx;Rx1=mxx;Ry0=mny;Ry1=mxy;
    for(int y=0;y<H;y++)regm[y]=0;
    for(int y=Ry0;y<=Ry1;y++)for(int x=Rx0;x<=Rx1;x++) regm[y]|=1ULL<<x;
    rbest=0;rnodes=0;rnodelim=nodelim;
    rdfs(0);
    for(int i=0;i<rbest;i++) placeP(rx[i],ry[i],ro[i]);
    if(nslots<oldn){
      // revert
      for(int i=0;i<rbest;i++){ int xx=rx[i],yy=ry[i]; int s=occsl[yy][xx]; if(s>=0) removeSlot(s); }
      for(int i=0;i<nrem;i++) placeP(savx[i],savy[i],savo[i]);
    }
    if(nslots>bestn) { savebest(out); fprintf(stderr,"improved %d iter %lld (uncovered %d)\n",bestn,iters,N*N-bestn*7); }
    if(bestn>=315) break;
  }
  fprintf(stderr,"iters=%lld best=%d\n",iters,bestn);
  { FILE*f=fopen(out,"w");
    for(int i=0;i<MAXP;i++) if(bsu[i]){int o=bso[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",bsx[i]+PL[o][j][0],bsy[i]+PL[o][j][1]);fprintf(f,"\n");}
    fclose(f); }
  printf("best=%d uncovered=%d\n",bestn,N*N-bestn*7);
  return 0;
}

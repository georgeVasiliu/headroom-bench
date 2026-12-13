#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static uint32_t rs=88172645u;
static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(uint32_t)n); }

int nplc;
int plc[MAXP][7];
int pminx[MAXP],pminy[MAXP],pmaxx[MAXP],pmaxy[MAXP];
int cellstart[NC+1];
int celllist[MAXP*7];
int occ[NC];
int pos[MAXP];
int stk[MAXP]; int nstk;
int bestp[MAXP]; int nbest=0;
int sh[8][7][2]; int nsh=0;

static void normsh(int pts[7][2], int out[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(pts[i][0]<mx)mx=pts[i][0]; if(pts[i][1]<my)my=pts[i][1]; }
  for(int i=0;i<7;i++){ out[i][0]=pts[i][0]-mx; out[i][1]=pts[i][1]-my; }
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){
      int a=out[i][0],b=out[i][1]; out[i][0]=out[j][0]; out[i][1]=out[j][1]; out[j][0]=a; out[j][1]=b; }
}
static int same(int a[7][2], int b[7][2]){
  for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0;
  return 1;
}
static void addshape(int out[7][2]){
  for(int i=0;i<nsh;i++) if(same(sh[i],out)) return;
  for(int i=0;i<7;i++){ sh[nsh][i][0]=out[i][0]; sh[nsh][i][1]=out[i][1]; }
  nsh++;
}
static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2], tmp[7][2], o[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    normsh(cur,o); addshape(o);
    for(int i=0;i<7;i++){ tmp[i][0]=-cur[i][0]; tmp[i][1]=cur[i][1]; }
    normsh(tmp,o); addshape(o);
  }
  nplc=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(sh[s][i][0]>w)w=sh[s][i][0]; if(sh[s][i][1]>h)h=sh[s][i][1]; }
    for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
      for(int i=0;i<7;i++) plc[nplc][i]=(sh[s][i][1]+dy)*N+(sh[s][i][0]+dx);
      pminx[nplc]=dx; pminy[nplc]=dy; pmaxx[nplc]=dx+w; pmaxy[nplc]=dy+h;
      nplc++;
    }
  }
  int *c=(int*)calloc(NC,sizeof(int));
  for(int p=0;p<nplc;p++) for(int i=0;i<7;i++) c[plc[p][i]]++;
  cellstart[0]=0;
  for(int i=0;i<NC;i++) cellstart[i+1]=cellstart[i]+c[i];
  int *fill=(int*)malloc(NC*sizeof(int));
  memcpy(fill,cellstart,NC*sizeof(int));
  for(int p=0;p<nplc;p++) for(int i=0;i<7;i++) celllist[fill[plc[p][i]]++]=p;
  free(c); free(fill);
  for(int i=0;i<NC;i++) occ[i]=-1;
  nstk=0;
  for(int p=0;p<nplc;p++) pos[p]=-1;
}
static inline void addp(int p){ stk[nstk++]=p; pos[p]=nstk-1; for(int i=0;i<7;i++) occ[plc[p][i]]=p; }
static inline void remp(int p){
  for(int i=0;i<7;i++) occ[plc[p][i]]=-1;
  int ip=pos[p]; int top=stk[--nstk];
  if(top!=p){ stk[ip]=top; pos[top]=ip; }
  pos[p]=-1;
}
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nbest;i++){ int p=bestp[i]; for(int k=0;k<7;k++) fprintf(f,"%d %d ",plc[p][k]%N,plc[p][k]/N); fprintf(f,"\n"); }
  fclose(f);
}
int findplc(int cells[7]){
  int m=cells[0];
  for(int i=1;i<7;i++) if(cells[i]<m) m=cells[i];
  for(int j=cellstart[m];j<cellstart[m+1];j++){
    int q=celllist[j]; int ok=1;
    for(int a=0;a<7;a++){ int found=0; for(int b=0;b<7;b++) if(plc[q][b]==cells[a]){found=1;break;} if(!found){ok=0;break;} }
    if(ok) return q;
  }
  return -1;
}
/* ---- window exact solve ---- */
static int isfree[NC];
static int boxcells[NC]; static int nboxcells;
static int bx0,by0,bx1,by1;
static int bestlocal, nbl_, ncur;
static int bestlist[64], curlist[64];
static long nodes; static long nodelimit;
static inline int inside(int p){ return pminx[p]>=bx0&&pmaxx[p]<bx1&&pminy[p]>=by0&&pmaxy[p]<by1; }
static void dfs(int cnt,int nfreeb){
  int feas[200];
  if(cnt>bestlocal){ bestlocal=cnt; nbl_=ncur; memcpy(bestlist,curlist,sizeof(int)*ncur); }
  if(cnt + nfreeb/7 <= bestlocal) return;
  if(++nodes>nodelimit) return;
  int bc=-1,bmin=1000000,bnf=0;
  int tf[200];
  for(int i=0;i<nboxcells;i++){
    int c=boxcells[i];
    if(!isfree[c]) continue;
    int nf=0;
    for(int j=cellstart[c];j<cellstart[c+1];j++){
      int q=celllist[j];
      if(!inside(q)) continue;
      int ok=1;
      for(int k=0;k<7;k++) if(!isfree[plc[q][k]]){ok=0;break;}
      if(ok) tf[nf++]=q;
    }
    if(nf<bmin){ bmin=nf; bc=c; bnf=nf; memcpy(feas,tf,sizeof(int)*nf); if(nf<=1) break; }
  }
  if(bc<0) return;
  for(int i=0;i<bnf;i++){
    int q=feas[i];
    for(int k=0;k<7;k++) isfree[plc[q][k]]=0;
    curlist[ncur++]=q;
    dfs(cnt+1,nfreeb-7);
    ncur--;
    for(int k=0;k<7;k++) isfree[plc[q][k]]=1;
    if(nodes>nodelimit) return;
  }
  if(bnf>0){
    isfree[bc]=0; dfs(cnt,nfreeb-1); isfree[bc]=1;
  }
}
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):20.0;
  rs = argc>2?(uint32_t)strtoul(argv[2],0,10):12345u;
  if(rs==0) rs=1;
  nodelimit = argc>3?atol(argv[3]):2000;
  build();
  FILE*f=fopen(argv[4],"r");
  int v[14];
  while(fscanf(f,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d",&v[0],&v[1],&v[2],&v[3],&v[4],&v[5],&v[6],&v[7],&v[8],&v[9],&v[10],&v[11],&v[12],&v[13])==14){
    int cells[7]; for(int i=0;i<7;i++) cells[i]=v[2*i+1]*N+v[2*i];
    int p=findplc(cells); if(p<0){fprintf(stderr,"bad\n");return 1;} addp(p);
  }
  fclose(f);
  nbest=nstk; for(int i=0;i<nstk;i++) bestp[i]=stk[i];
  fprintf(stderr,"start=%d\n",nbest);
  savebest("best4.txt");
  clock_t t0=clock();
  long iters=0, sinceimp=0;
  int removed[MAXP];
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    int w=6+rndi(7), h=6+rndi(7);
    int cx=rndi(N), cy=rndi(N);
    int wx0=cx-w/2, wy0=cy-h/2, wx1=wx0+w, wy1=wy0+h;
    int nr=0;
    for(int i=nstk-1;i>=0;i--){
      int p=stk[i];
      if(pmaxx[p]>=wx0&&pminx[p]<wx1&&pmaxy[p]>=wy0&&pminy[p]<wy1){ removed[nr++]=p; remp(p); }
    }
    if(nr==0) continue;
    bx0=wx0-3; by0=wy0-3; bx1=wx1+3; by1=wy1+3;
    if(bx0<0)bx0=0; if(by0<0)by0=0; if(bx1>N)bx1=N; if(by1>N)by1=N;
    nboxcells=0; int nfreeb=0;
    for(int y=by0;y<by1;y++)for(int x=bx0;x<bx1;x++){
      int c=y*N+x; boxcells[nboxcells++]=c;
      if(occ[c]<0){ isfree[c]=1; nfreeb++; } else isfree[c]=0;
    }
    bestlocal=0; nbl_=0; ncur=0; nodes=0;
    dfs(0,nfreeb);
    int newn=nstk+bestlocal;
    int oldn=nstk+nr;
    if(newn>oldn || (newn==oldn && (rnd()&3)==0)){
      for(int i=0;i<nbl_;i++) addp(bestlist[i]);
      if(nstk>nbest){ nbest=nstk; for(int i=0;i<nstk;i++) bestp[i]=stk[i]; sinceimp=0;
        fprintf(stderr,"it=%ld best=%d\n",iters,nbest); savebest("best4.txt"); }
      else sinceimp++;
    } else {
      for(int i=0;i<nr;i++) addp(removed[i]);
      sinceimp++;
    }
    if(sinceimp>4000){
      while(nstk>0) remp(stk[nstk-1]);
      for(int i=0;i<nbest;i++) addp(bestp[i]);
      sinceimp=0;
    }
  }
  fprintf(stderr,"done iters=%ld best=%d\n",iters,nbest);
  savebest("best4.txt");
  return 0;
}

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
int nblk[MAXP];
int cnt[NC];
int occ[NC];
int pos[MAXP];
int stk[MAXP]; int nstk;
int bestp[MAXP]; int nbest=0;
int freecells[NC]; int nfree; int fpos[NC];
int sh[8][7][2]; int nsh=0;
int mask[NC];
double deadline;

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
      int ok=1;
      for(int i=0;i<7;i++){ int c=(sh[s][i][1]+dy)*N+(sh[s][i][0]+dx); if(!mask[c]){ok=0;break;} plc[nplc][i]=c; }
      if(!ok) continue;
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
  memset(nblk,0,sizeof(int)*nplc);
  nfree=0;
  for(int i=0;i<NC;i++){occ[i]=-1;cnt[i]=cellstart[i+1]-cellstart[i];fpos[i]=-1;}
  for(int i=0;i<NC;i++) if(mask[i]){ fpos[i]=nfree; freecells[nfree++]=i; }
  nstk=0;
  for(int p=0;p<nplc;p++) pos[p]=-1;
}
static inline void addp(int p){
  stk[nstk++]=p; pos[p]=nstk-1;
  for(int i=0;i<7;i++){
    int cc=plc[p][i];
    occ[cc]=p;
    int fp=fpos[cc]; int last=freecells[--nfree]; freecells[fp]=last; fpos[last]=fp; fpos[cc]=-1;
    for(int j=cellstart[cc];j<cellstart[cc+1];j++){
      int q=celllist[j];
      if(nblk[q]++==0){ for(int k=0;k<7;k++) cnt[plc[q][k]]--; }
    }
  }
}
static inline void remp(int p){
  for(int i=0;i<7;i++){
    int cc=plc[p][i];
    occ[cc]=-1;
    fpos[cc]=nfree; freecells[nfree++]=cc;
    for(int j=cellstart[cc];j<cellstart[cc+1];j++){
      int q=celllist[j];
      if(--nblk[q]==0){ for(int k=0;k<7;k++) cnt[plc[q][k]]++; }
    }
  }
  int ip=pos[p]; int top=stk[--nstk];
  if(top!=p){ stk[ip]=top; pos[top]=ip; }
  pos[p]=-1;
}
static int candbuf[512];
static void fill(int *added,int *nadded){
  for(;;){
    int bc=-1,bcnt=1000000;
    for(int i=0;i<nfree;i++){
      int c=freecells[i]; int cc=cnt[c];
      if(cc==0) continue;
      if(cc<bcnt){ bcnt=cc; bc=c; if(cc==1) break; }
      else if(cc==bcnt && (rnd()&3)==0) bc=c;
    }
    if(bc<0) break;
    int nc2=0;
    for(int j=cellstart[bc];j<cellstart[bc+1];j++){ int q=celllist[j]; if(nblk[q]==0) candbuf[nc2++]=q; }
    int p=candbuf[rndi(nc2)];
    addp(p); added[(*nadded)++]=p;
  }
}
static void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nbest;i++){ int p=bestp[i]; for(int k=0;k<7;k++) fprintf(f,"%d %d ",plc[p][k]%N,plc[p][k]/N); fprintf(f,"\n"); }
  fclose(f);
}
static void clearall(void){ while(nstk>0) remp(stk[nstk-1]); }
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
static int removed[MAXP], addlist[MAXP];
int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):20.0;
  rs = argc>2?(uint32_t)strtoul(argv[2],0,10):12345u;
  int mode = argc>3?atoi(argv[3]):0;
  if(rs==0) rs=1;
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    int c=y*N+x;
    if(mode==0) mask[c]=1;
    else if(mode==1) mask[c]=(x>=42||y>=42);
    else if(mode==2) mask[c]=(x>=42);
    else if(mode==3) mask[c]=(y>=42);
    else if(mode==4) mask[c]=0;
    else mask[c]=1;
  }
  if(mode==4){ int W=atoi(argv[4]),H=atoi(argv[5]); for(int y=0;y<N;y++)for(int x=0;x<N;x++) mask[y*N+x]=(x<W&&y<H); }
  build();
  fprintf(stderr,"mode=%d nplc=%d cells=%d\n",mode,nplc,nfree);
  clock_t t0=clock();
  int added[MAXP],na=0;
  na=0; fill(added,&na);
  nbest=nstk; for(int i=0;i<nstk;i++) bestp[i]=stk[i];
  fprintf(stderr,"greedy=%d\n",nbest);
  long iters=0; long sinceimp=0;
  double T=0.3;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    int w,h,cx,cy;
    int md=rndi(3);
    if(md==0){ w=4+rndi(8); h=4+rndi(8); }
    else if(md==1){ w=8+rndi(14); h=4+rndi(5); }
    else { w=4+rndi(5); h=8+rndi(14); }
    cx=rndi(N); cy=rndi(N);
    int x0=cx-w/2, y0=cy-h/2;
    int nr=0;
    for(int i=nstk-1;i>=0;i--){
      int p=stk[i];
      if(pmaxx[p]>=x0&&pminx[p]<x0+w&&pmaxy[p]>=y0&&pminy[p]<y0+h){ removed[nr++]=p; remp(p); }
    }
    if(nr==0) continue;
    int oldn=nstk;
    int nb=0; fill(addlist,&nb);
    int newn=nstk;
    int accept;
    if(newn>=oldn) accept=1;
    else accept = ((double)(rnd()%1000000)/1000000.0 < exp((newn-oldn)/T));
    if(accept){
      if(newn>nbest){ nbest=newn; for(int i=0;i<nstk;i++) bestp[i]=stk[i]; sinceimp=0;
        fprintf(stderr,"it=%ld best=%d\n",iters,nbest); savebest("best.txt"); }
      else sinceimp++;
    } else {
      for(int i=0;i<nb;i++) remp(addlist[i]);
      for(int i=0;i<nr;i++) addp(removed[i]);
      sinceimp++;
    }
    if(sinceimp>300000){ /* restart from best */
      clearall();
      for(int i=0;i<nbest;i++) addp(bestp[i]);
      sinceimp=0;
    }
  }
  fprintf(stderr,"done iters=%ld best=%d\n",iters,nbest);
  savebest("best.txt");
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define MAXPL 24000

static int pcell[MAXPL][7];
static int pminx[MAXPL],pmaxx[MAXPL],pminy[MAXPL],pmaxy[MAXPL];
static int np=0;
static unsigned char occ[NN];   /* 0 free, 1 fixed occupied */
static int curpieces[MAXPL][7];
static int ncur=0;
static int bestn=-1;
static int bestpieces[MAXPL][7];
static clock_t t0; static double tlim=8.0;
static int stop=0;

static unsigned long rs=88172645463325252UL;
static unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void writefile(void){
  FILE*f=fopen("cand.txt","w");
  for(int i=0;i<bestn;i++){
    for(int t=0;t<7;t++){ int c=bestpieces[i][t]; fprintf(f,"%d %d ",c%N,c/N); }
    fprintf(f,"\n");
  }
  fclose(f);
}

/* window state */
static int wx,wy,wx0,wy0;
static unsigned char wocc[400];  /* local occupancy: 0 free, 1 occupied, 2 decided-empty */
static int wpl[20000][7]; static int nwp=0;
static int wplc[400][600]; static int wcnt[400];
static int stackw[400], nstack;
static int bestw, bestws[400], bestwn;
static long wnodes, wcap;

static void wdfs(int first){
  if(stop) return;
  if(++wnodes>wcap) return;
  if(nstack>bestw){ bestw=nstack; bestwn=nstack; memcpy(bestws,stackw,sizeof(int)*nstack); }
  int rem=0;
  for(int i=0;i<wx*wy;i++) if(wocc[i]==0) rem++;
  if(nstack+rem/7<=bestw) return;
  int c=first;
  while(c<wx*wy && wocc[c]) c++;
  if(c==wx*wy) return;
  for(int k=0;k<wcnt[c];k++){
    int id=wplc[c][k];
    int j; for(j=0;j<7;j++) if(wocc[wpl[id][j]]) break;
    if(j<7) continue;
    for(j=0;j<7;j++) wocc[wpl[id][j]]=1;
    stackw[nstack++]=id;
    wdfs(c+1);
    nstack--;
    for(j=0;j<7;j++) wocc[wpl[id][j]]=0;
    if(stop||wnodes>wcap) return;
  }
  wocc[c]=2;
  wdfs(c+1);
  wocc[c]=0;
}

int main(int argc,char**argv){
  t0=clock();
  if(argc>1) tlim=atof(argv[1]);
  /* build orientations/placements */
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int ori[8][7][2]; int no=0;
  int cur[7][2]; memcpy(cur,base,sizeof(base));
  for(int r=0;r<4;r++){
    for(int t=0;t<7;t++){int nx=cur[t][1], ny=-cur[t][0]; cur[t][0]=nx; cur[t][1]=ny;}
    for(int rf=0;rf<2;rf++){
      int q[7][2];
      for(int t=0;t<7;t++){ q[t][0]= rf? -cur[t][0] : cur[t][0]; q[t][1]=cur[t][1]; }
      int mx=q[0][0],my=q[0][1];
      for(int t=1;t<7;t++){ if(q[t][0]<mx)mx=q[t][0]; if(q[t][1]<my)my=q[t][1]; }
      for(int t=0;t<7;t++){q[t][0]-=mx;q[t][1]-=my;}
      int dup=0;
      for(int o=0;o<no&&!dup;o++){
        int same=1;
        for(int t=0;t<7&&same;t++){int found=0;for(int u=0;u<7;u++) if(ori[o][u][0]==q[t][0]&&ori[o][u][1]==q[t][1]){found=1;break;} if(!found)same=0;}
        if(same) dup=1;
      }
      if(!dup){ memcpy(ori[no],q,sizeof(q)); no++; }
    }
  }
  for(int o=0;o<no;o++){
    int w=0,h=0;
    for(int t=0;t<7;t++){ if(ori[o][t][0]>w)w=ori[o][t][0]; if(ori[o][t][1]>h)h=ori[o][t][1]; }
    for(int dx=0;dx+w<N;dx++) for(int dy=0;dy+h<N;dy++){
      for(int t=0;t<7;t++) pcell[np][t]=(dy+ori[o][t][1])*N + (dx+ori[o][t][0]);
      { int mnx=N,mxx=-1,mny=N,mxy=-1;
        for(int t=0;t<7;t++){ int xx=pcell[np][t]%N, yy=pcell[np][t]/N;
          if(xx<mnx)mnx=xx; if(xx>mxx)mxx=xx; if(yy<mny)mny=yy; if(yy>mxy)mxy=yy; }
        pminx[np]=mnx; pmaxx[np]=mxx; pminy[np]=mny; pmaxy[np]=mxy; }
      np++;
    }
  }
  fprintf(stderr,"placements=%d\n",np);
  /* read solution */
  FILE*f=fopen("solution.txt","r");
  if(!f){ fprintf(stderr,"no solution\n"); return 1; }
  ncur=0;
  int v[14];
  while(1){
    int got=0;
    for(int t=0;t<14;t++){ if(fscanf(f,"%d",&v[t])!=1) break; got++; }
    if(got<14) break;
    for(int t=0;t<7;t++) curpieces[ncur][t]=v[2*t+1]*N+v[2*t];
    ncur++;
    if(ncur>=MAXPL) break;
  }
  fclose(f);
  fprintf(stderr,"read %d pieces\n",ncur);
  bestn=ncur; memcpy(bestpieces,curpieces,sizeof(int)*7*ncur);
  memset(occ,0,sizeof(occ));
  for(int i=0;i<ncur;i++) for(int t=0;t<7;t++) occ[curpieces[i][t]]=1;
  long iters=0;
  int wsize[8]={6,7,8,9,10,11,12,14};
  while(!stop){
    iters++;
    if((iters&31)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim){stop=1;break;} }
    wx=wsize[rnd()%8]; wy=wsize[rnd()%8];
    wx0=rnd()%(N-wx+1); wy0=rnd()%(N-wy+1);
    /* remove pieces intersecting window */
    int removed=0;
    static int newcur[MAXPL][7]; int nn=0;
    for(int i=0;i<ncur;i++){
      int hit=0;
      for(int t=0;t<7;t++){ int x=curpieces[i][t]%N, y=curpieces[i][t]/N;
        if(x>=wx0&&x<wx0+wx&&y>=wy0&&y<wy0+wy){hit=1;break;} }
      if(hit){ removed++; for(int t=0;t<7;t++) occ[curpieces[i][t]]=0; }
      else { for(int t=0;t<7;t++) newcur[nn][t]=curpieces[i][t]; nn++; }
    }
    /* build window local grid */
    for(int i=0;i<wx*wy;i++) wocc[i]=0;
    for(int x=wx0;x<wx0+wx;x++) for(int y=wy0;y<wy0+wy;y++)
      if(occ[y*N+x]) wocc[(y-wy0)*wx+(x-wx0)]=1;
    for(int i=0;i<wx*wy;i++) wcnt[i]=0;
    nwp=0;
    for(int p=0;p<np;p++){
      if(pminx[p]<wx0||pmaxx[p]>=wx0+wx||pminy[p]<wy0||pmaxy[p]>=wy0+wy) continue;
      for(int t=0;t<7;t++) wpl[nwp][t]=(pcell[p][t]/N-wy0)*wx+(pcell[p][t]%N-wx0);
      for(int t=0;t<7;t++){ int c=wpl[nwp][t]; if(wcnt[c]<600) wplc[c][wcnt[c]++]=nwp; }
      nwp++;
    }
    nstack=0; bestw=-1; bestwn=0; wnodes=0; wcap=30000;
    wdfs(0);
    if(stop) break;
    int newtotal=nn+bestw; int bad=0;
    if(newtotal>ncur){
      { static unsigned char chk[NN]; memset(chk,0,sizeof(chk));
        for(int i=0;i<nn&&!bad;i++) for(int t=0;t<7;t++){ int c=newcur[i][t]; if(chk[c])bad=1; chk[c]=1; }
        for(int i=0;i<bestwn&&!bad;i++){ int id=bestws[i];
          for(int t=0;t<7;t++){ int c=wpl[id][t]; int g=((c/wx)+wy0)*N + ((c%wx)+wx0); if(chk[g])bad=1; chk[g]=1; } }
      }
      if(bad) newtotal=-1;
    }
    if(newtotal>ncur && !bad){
      int m=0;
      for(int i=0;i<nn;i++){ for(int t=0;t<7;t++) curpieces[m][t]=newcur[i][t]; m++; }
      for(int i=0;i<bestwn;i++){ int id=bestws[i];
        for(int t=0;t<7;t++){ int c=wpl[id][t]; curpieces[m][t]=((c/wx)+wy0)*N + ((c%wx)+wx0); }
        m++;
      }
      ncur=m;
      memset(occ,0,sizeof(occ));
      for(int i=0;i<ncur;i++) for(int t=0;t<7;t++) occ[curpieces[i][t]]=1;
      if(ncur>bestn){ bestn=ncur; memcpy(bestpieces,curpieces,sizeof(int)*7*ncur); writefile();
        fprintf(stderr,"improved to %d at iter %ld t=%.2f\n",bestn,iters,(double)(clock()-t0)/CLOCKS_PER_SEC); }
    } else {
      /* restore */
      for(int i=0;i<nn;i++){ for(int t=0;t<7;t++) curpieces[i][t]=newcur[i][t]; }
      /* rebuild occ fully to be safe */
      memset(occ,0,sizeof(occ));
      for(int i=0;i<ncur;i++) for(int t=0;t<7;t++) occ[curpieces[i][t]]=1;
    }
  }
  fprintf(stderr,"FINAL %d iters=%ld\n",bestn,iters);
  writefile();
  return 0;
}

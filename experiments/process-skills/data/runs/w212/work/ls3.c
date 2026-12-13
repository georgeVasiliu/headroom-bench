#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define H 47
#define N (W*H)
#define MAXPL 20000
#define MAXPC 400

static int SH[8][7][2]; static int nsh=0;
static int PL[MAXPL][7]; static int npl=0;
static int *bycell[N]; static int nby[N];

static int occ[N];
static int curP[MAXPC]; static int ncur=0;
static int posP[MAXPL];
static int bestP[MAXPC]; static int nbest=0;

static int pos[N]; static int freeList[N]; static int nfree=0;
static int order[N];

static unsigned long rs=88172645463325252UL;
static inline unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void genshapes(void){
  int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P0,sizeof P0); nsh=0;
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=cur[i][0];t[i][1]=cur[i][1];}
      if(f)for(int i=0;i<7;i++)t[i][0]=-t[i][0];
      int mnx=999,mny=999;
      for(int i=0;i<7;i++){if(t[i][0]<mnx)mnx=t[i][0];if(t[i][1]<mny)mny=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mnx;t[i][1]-=mny;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
        if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
          int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int k=0;k<nsh;k++){int same=1;
        for(int i=0;i<7;i++)if(SH[k][i][0]!=t[i][0]||SH[k][i][1]!=t[i][1]){same=0;break;}
        if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){SH[nsh][i][0]=t[i][0];SH[nsh][i][1]=t[i][1];}nsh++;}
    }
    for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
  }
}

static void buildpl(void){
  npl=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(SH[s][i][0]>w)w=SH[s][i][0];if(SH[s][i][1]>h)h=SH[s][i][1];}
    w++;h++;
    for(int ox=0;ox+w<=W;ox++)for(int oy=0;oy+h<=H;oy++){
      for(int i=0;i<7;i++) PL[npl][i]=(oy+SH[s][i][1])*W+ox+SH[s][i][0];
      npl++;
    }
  }
  for(int c=0;c<N;c++)nby[c]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)nby[PL[p][i]]++;
  for(int c=0;c<N;c++)bycell[c]=(int*)malloc(sizeof(int)*(nby[c]+1));
  int *fc=(int*)calloc(N,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=PL[p][i];bycell[c][fc[c]++]=p;}
  free(fc);
}

static inline void takeFree(int c){ int i=pos[c]; int last=freeList[--nfree]; freeList[i]=last; pos[last]=i; pos[c]=-1; }
static inline void giveFree(int c){ pos[c]=nfree; freeList[nfree++]=c; }

static inline void placeP(int p){
  posP[p]=ncur; curP[ncur++]=p;
  for(int k=0;k<7;k++){ int q=PL[p][k]; occ[q]=p; takeFree(q); }
}
static inline void removeP(int p){
  for(int k=0;k<7;k++){ int q=PL[p][k]; occ[q]=-1; giveFree(q); }
  int i=posP[p]; int last=curP[--ncur]; curP[i]=last; posP[last]=i;
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  if(!f)return;
  for(int i=0;i<nbest;i++){
    int p=bestP[i];
    for(int k=0;k<7;k++){ int q=PL[p][k]; fprintf(f,"%d %d",q%W,q/W); if(k<6)fputc(' ',f); }
    fputc('\n',f);
  }
  fclose(f);
}

static int selfcheck(void){
  static int cnt[N]; memset(cnt,0,sizeof cnt);
  for(int i=0;i<nbest;i++){ int p=bestP[i]; for(int k=0;k<7;k++){int q=PL[p][k]; if(q<0||q>=N)return 0; cnt[q]++;} }
  for(int c=0;c<N;c++) if(cnt[c]>1) return 0;
  return 1;
}

static clock_t t0;
static double TLIM;
static inline double elapsed(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static void polish(long iters){
  int conf[8],bconf[8];
  for(long it=0;it<iters;it++){
    if((it&255)==0 && elapsed()>=TLIM) return;
    int c=freeList[rnd()%(unsigned long)nfree];
    int bestk=99,bestp=-1,tie=0,bnc=0;
    for(int j=0;j<nby[c];j++){
      int p=bycell[c][j]; int nconf=0;
      for(int k=0;k<7;k++){ int o=occ[PL[p][k]];
        if(o>=0){ int dup=0; for(int m=0;m<nconf;m++) if(conf[m]==o){dup=1;break;} if(!dup) conf[nconf++]=o; } }
      if(nconf<bestk){ bestk=nconf; bestp=p; tie=1; memcpy(bconf,conf,sizeof(int)*nconf); bnc=nconf; }
      else if(nconf==bestk){ tie++; if(rnd()%(unsigned long)tie==0){ bestp=p; memcpy(bconf,conf,sizeof(int)*nconf); bnc=nconf; } }
    }
    if(bestp<0) continue;
    int acc=0;
    if(bestk<=1) acc=1;
    else if(bestk==2) acc=((rnd()%100)<3);
    else if(bestk==3) acc=((rnd()%1000)<2);
    if(!acc) continue;
    for(int m=0;m<bnc;m++) removeP(bconf[m]);
    placeP(bestp);
    if(ncur>nbest){ nbest=ncur; memcpy(bestP,curP,sizeof(int)*ncur); saveBest("/work/best2.txt"); }
  }
}

int main(int argc,char**argv){
  TLIM = argc>1?atof(argv[1]):1.3;
  long seed = argc>2?atol(argv[2]):1;
  rs = 88172645463325252UL ^ (unsigned long)(seed*2654435761UL+12345UL);
  t0=clock();
  genshapes(); buildpl();
  for(int c=0;c<N;c++) occ[c]=-1;
  nfree=0; for(int c=0;c<N;c++){ freeList[nfree]=c; pos[c]=nfree; nfree++; }
  ncur=0;
  for(int i=0;i<N;i++) order[i]=i;

  long fills=0;
  int cand[400];
  while(elapsed()<TLIM){
    fills++;
    while(ncur>0) removeP(curP[ncur-1]);
    int mode=(int)(rnd()%10);
    if(mode<7){
      /* scan order (row-major), random candidate */
      for(int c=0;c<N;c++){
        if(occ[c]!=-1) continue;
        int nc=0;
        for(int j=0;j<nby[c];j++){ int p=bycell[c][j]; int ok=1;
          for(int k=0;k<7;k++) if(occ[PL[p][k]]>=0){ok=0;break;}
          if(ok) cand[nc++]=p; }
        if(nc) placeP(cand[rnd()%(unsigned long)nc]);
      }
    } else {
      /* random cell order, random candidate */
      for(int i=0;i<N;i++) order[i]=i;
      for(int i=N-1;i>0;i--){ int j=(int)(rnd()%(unsigned long)(i+1)); int t=order[i];order[i]=order[j];order[j]=t; }
      for(int ii=0;ii<N;ii++){
        int c=order[ii];
        if(occ[c]!=-1) continue;
        int nc=0;
        for(int j=0;j<nby[c];j++){ int p=bycell[c][j]; int ok=1;
          for(int k=0;k<7;k++) if(occ[PL[p][k]]>=0){ok=0;break;}
          if(ok) cand[nc++]=p; }
        if(nc) placeP(cand[rnd()%(unsigned long)nc]);
      }
    }
    /* final sweep polish */
    int changed=1;
    while(changed){
      changed=0;
      for(int c=0;c<N;c++){
        if(occ[c]!=-1) continue;
        int nc=0;
        for(int j=0;j<nby[c];j++){ int p=bycell[c][j]; int ok=1;
          for(int k=0;k<7;k++) if(occ[PL[p][k]]>=0){ok=0;break;}
          if(ok) cand[nc++]=p; }
        if(nc){ placeP(cand[rnd()%(unsigned long)nc]); changed=1; }
      }
    }
    if(ncur>=nbest){
      if(ncur>nbest){ nbest=ncur; memcpy(bestP,curP,sizeof(int)*ncur); saveBest("/work/best2.txt"); }
      polish(40000);
    }
  }
  if(ncur>nbest){ nbest=ncur; memcpy(bestP,curP,sizeof(int)*ncur); }
  saveBest("/work/best2.txt");
  printf("FINAL %d selfcheck=%d fills=%ld\n",nbest,selfcheck(),fills);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int no; int shp[8][7][2];
int npl; int plc[40000][7];
int cellcnt[NC]; int *cellpl[NC]; int cellplbuf[NC][400];
char occ[NC]; int cnt[NC];
int solpl[400]; int nsol;
int bestpl[400]; int nbest;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
void setup(){
  int cur[7][2],t; int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){t=cur[i][0];cur[i][0]=cur[i][1];cur[i][1]=-t;}
    for(int mir=0;mir<2;mir++){
      int c2[7][2];
      for(int i=0;i<7;i++){c2[i][0]=mir?-cur[i][0]:cur[i][0];c2[i][1]=cur[i][1];}
      int mnx=1000,mny=1000;
      for(int i=0;i<7;i++){if(c2[i][0]<mnx)mnx=c2[i][0];if(c2[i][1]<mny)mny=c2[i][1];}
      int nm[7][2];
      for(int i=0;i<7;i++){nm[i][0]=c2[i][0]-mnx;nm[i][1]=c2[i][1]-mny;}
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(nm[j][0]<nm[i][0]||(nm[j][0]==nm[i][0]&&nm[j][1]<nm[i][1])){
        t=nm[i][0];nm[i][0]=nm[j][0];nm[j][0]=t;t=nm[i][1];nm[i][1]=nm[j][1];nm[j][1]=t;}
      int dup=0;
      for(int k=0;k<nseen;k++){int s=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=nm[i][0]||seen[k][i][1]!=nm[i][1]){s=0;break;}if(s){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[nseen][i][0]=nm[i][0];seen[nseen][i][1]=nm[i][1];}nseen++;}
    }
  }
  no=nseen;
  for(int k=0;k<no;k++)for(int i=0;i<7;i++){shp[k][i][0]=seen[k][i][0];shp[k][i][1]=seen[k][i][1];}
  npl=0;
  for(int k=0;k<no;k++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shp[k][i][0]>mw)mw=shp[k][i][0];if(shp[k][i][1]>mh)mh=shp[k][i][1];}
    for(int dy=0;dy+mh<N;dy++)for(int dx=0;dx+mw<N;dx++){
      for(int i=0;i<7;i++) plc[npl][i]=(dy+shp[k][i][1])*N+(dx+shp[k][i][0]);
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(plc[npl][j]<plc[npl][i]){t=plc[npl][i];plc[npl][i]=plc[npl][j];plc[npl][j]=t;}
      npl++;
    }
  }
  for(int i=0;i<NC;i++){cellcnt[i]=0;cellpl[i]=cellplbuf[i];}
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=plc[p][i];cellpl[c][cellcnt[c]++]=p;}
}
static inline void occupy(int p){ for(int i=0;i<7;i++){int c=plc[p][i]; occ[c]=1; for(int q=0;q<cellcnt[c];q++){int pp=cellpl[c][q]; for(int j=0;j<7;j++) cnt[plc[pp][j]]--;}} }
/* pattern pieces */
int npfp; int fp[20][7][2]; /* fundamental pieces */
/* region = free cells; fill greedily */
int freec[NC]; char isfree[NC];
int greedfill(){
  nsol=0;
  while(1){
    int bc=-1,bv=1<<30;
    for(int i=0;i<NC;i++) if(isfree[i] && cnt[i]<bv){bv=cnt[i];bc=i; if(bv==0)break;}
    if(bc<0) break;
    if(bv==0){ isfree[bc]=0; for(int q=0;q<cellcnt[bc];q++){int pp=cellpl[bc][q];for(int j=0;j<7;j++)cnt[plc[pp][j]]--;} continue; }
    int cand[400]; int nc=0;
    for(int q=0;q<cellcnt[bc];q++){int p=cellpl[bc][q];int ok=1;for(int j=0;j<7;j++){int c=plc[p][j]; if(!isfree[c]||occ[c]){ok=0;break;}} if(ok)cand[nc++]=p;}
    if(!nc){ isfree[bc]=0; for(int q=0;q<cellcnt[bc];q++){int pp=cellpl[bc][q];for(int j=0;j<7;j++)cnt[plc[pp][j]]--;} continue; }
    int p=cand[rnd(nc)];
    occupy(p); solpl[nsol++]=p;
  }
  return nsol;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):20.0;
  clock_t t0=clock();
  setup();
  /* fundamental tiling pieces from 7x14 torus */
  int t[14][7][2]={
   {{0,0},{1,0},{1,1},{0,2},{1,2},{2,2},{3,2}},
   {{0,1},{4,1},{5,1},{6,1},{6,2},{0,3},{6,3}},
   {{2,0},{2,1},{3,1},{0,13},{1,13},{2,13},{3,13}},
   {{3,0},{4,0},{5,0},{6,0},{3,12},{4,12},{4,13}},
   {{4,2},{5,2},{5,3},{0,4},{4,4},{5,4},{6,4}},
   {{1,3},{2,3},{3,3},{4,3},{3,4},{3,5},{4,5}},
   {{1,4},{2,4},{2,5},{1,6},{2,6},{3,6},{4,6}},
   {{0,5},{1,5},{5,5},{6,5},{0,6},{0,7},{1,7}},
   {{5,6},{6,6},{6,7},{0,8},{1,8},{5,8},{6,8}},
   {{2,7},{3,7},{4,7},{5,7},{4,8},{4,9},{5,9}},
   {{2,8},{3,8},{3,9},{2,10},{3,10},{4,10},{5,10}},
   {{3,11},{4,11},{5,11},{6,11},{5,12},{5,13},{6,13}},
   {{0,9},{1,9},{2,9},{6,9},{1,10},{1,11},{2,11}},
   {{0,10},{6,10},{0,11},{0,12},{1,12},{2,12},{6,12}}};
  npfp=14; memcpy(fp,t,sizeof(t));
  nbest=0; int bestox=0,bestoy=0,bestmir=0;
  for(int mir=0;mir<2;mir++)for(int ox=0;ox<7;ox++)for(int oy=0;oy<14;oy++){
    /* build pattern placement: pieces = fp mirrored in x, translated by (ox+7i, oy+14j) */
    memset(occ,0,sizeof(occ)); nsol=0;
    for(int i=-1;i<=8;i++)for(int j=-1;j<=5;j++){
      int bx=ox+7*i, by=oy+14*j;
      for(int f=0;f<npfp;f++){
        int cells[7][2]; int ok=1;
        for(int c=0;c<7;c++){
          int x=fp[f][c][0]; if(mir) x=-x; /* mirror */
          x+=bx; int y=fp[f][c][1]+by;
          if(x<0||x>=N||y<0||y>=N){ok=0;break;}
          cells[c][0]=x;cells[c][1]=y;
        }
        if(!ok) continue;
        int ov=0;
        for(int c=0;c<7;c++) if(occ[cells[c][1]*N+cells[c][0]]){ov=1;break;}
        if(ov) continue;
        for(int c=0;c<7;c++) occ[cells[c][1]*N+cells[c][0]]=1;
        /* store as pseudo placement: find matching placement id later; store cells */
        /* we will store raw cells in a temp array */
        solpl[nsol]=-(f*1000+i*100+j*10+mir); /* placeholder */
        nsol++;
      }
    }
    int npat=nsol;
    /* recompute occ and gather free region */
    /* redo properly: store cells */
    /* (we only need counts, so recompute) */
    int nfree=0;
    for(int i=0;i<NC;i++){ isfree[i]= occ[i]?0:1; if(isfree[i])nfree++; }
    if(nfree<7) continue;
    /* init cnt = number of placements fully inside free region covering cell */
    for(int i=0;i<NC;i++) cnt[i]=0;
    for(int p=0;p<npl;p++){
      int ok=1;
      for(int j=0;j<7;j++) if(!isfree[plc[p][j]]){ok=0;break;}
      if(!ok) continue;
      for(int j=0;j<7;j++) cnt[plc[p][j]]++;
    }
    int bestfill=0; int bestfillsol[400];
    int tries = nfree>200? 60:200;
    for(int tr=0;tr<tries;tr++){
      /* reset isfree/cnt */
      for(int i=0;i<NC;i++){ if(!occ[i]) isfree[i]=1; }
      for(int i=0;i<NC;i++) cnt[i]=0;
      for(int p=0;p<npl;p++){int ok=1;for(int j=0;j<7;j++) if(!isfree[plc[p][j]]){ok=0;break;} if(!ok)continue; for(int j=0;j<7;j++) cnt[plc[p][j]]++;}
      int r=greedfill();
      if(r>bestfill){bestfill=r;memcpy(bestfillsol,solpl,sizeof(int)*r);}
    }
    int tot=npat+bestfill;
    if(tot>nbest){
      nbest=tot; bestox=ox;bestoy=oy;bestmir=mir;
      fprintf(stderr,"mir%d off(%d,%d) pat=%d fill=%d tot=%d\n",mir,ox,oy,npat,bestfill,tot);
    }
  }
  fprintf(stderr,"BEST %d mir=%d off=(%d,%d)  time %.1f\n",nbest,bestmir,bestox,bestoy,(double)(clock()-t0)/CLOCKS_PER_SEC);
  /* output the best solution */
  memset(occ,0,sizeof(occ)); FILE*f=fopen("best3.txt","w"); int tot=0;
  for(int i=-1;i<=8;i++)for(int j=-1;j<=5;j++){
    int bx=bestox+7*i, by=bestoy+14*j;
    for(int f2=0;f2<npfp;f2++){
      int cells[7][2]; int ok=1;
      for(int c=0;c<7;c++){int x=fp[f2][c][0]; if(bestmir)x=-x; x+=bx; int y=fp[f2][c][1]+by;
        if(x<0||x>=N||y<0||y>=N){ok=0;break;} cells[c][0]=x;cells[c][1]=y;}
      if(!ok)continue;
      int ov=0; for(int c=0;c<7;c++) if(occ[cells[c][1]*N+cells[c][0]]){ov=1;break;}
      if(ov)continue;
      for(int c=0;c<7;c++) occ[cells[c][1]*N+cells[c][0]]=1;
      for(int c=0;c<7;c++) fprintf(f,"%d %d ",cells[c][0],cells[c][1]);
      fprintf(f,"\n"); tot++;
    }
  }
  /* refill and append */
  for(int i=0;i<NC;i++){ isfree[i]=occ[i]?0:1; }
  for(int i=0;i<NC;i++) cnt[i]=0;
  for(int p=0;p<npl;p++){int ok=1;for(int j=0;j<7;j++) if(!isfree[plc[p][j]]){ok=0;break;} if(!ok)continue; for(int j=0;j<7;j++) cnt[plc[p][j]]++;}
  int bf=0; int bsol[400];
  for(int tr=0;tr<400;tr++){
    for(int i=0;i<NC;i++){ if(!occ[i]) isfree[i]=1; }
    for(int i=0;i<NC;i++) cnt[i]=0;
    for(int p=0;p<npl;p++){int ok=1;for(int j=0;j<7;j++) if(!isfree[plc[p][j]]){ok=0;break;} if(!ok)continue; for(int j=0;j<7;j++) cnt[plc[p][j]]++;}
    int r=greedfill();
    if(r>bf){bf=r;memcpy(bsol,solpl,sizeof(int)*r);}
  }
  for(int i=0;i<bf;i++){for(int j=0;j<7;j++){int c=plc[bsol[i]][j];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
  fclose(f);
  fprintf(stderr,"wrote %d pieces\n",tot+bf);
  return 0;
}

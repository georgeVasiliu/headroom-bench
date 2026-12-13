#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int no; int shp[8][7][2];
int npl; int plc[40000][7]; int plo[40000];
int cellcnt[NC]; int *cellpl[NC]; int cellplbuf[NC][400];
char occ[NC]; int cnt[NC];
int solpl[400]; int nsol;
int bestpl[400]; int nbest;
int holesleft;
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
      plo[npl]=k; npl++;
    }
  }
  for(int i=0;i<NC;i++){cellcnt[i]=0;cellpl[i]=cellplbuf[i];}
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=plc[p][i];cellpl[c][cellcnt[c]++]=p;}
  fprintf(stderr,"or %d pl %d\n",no,npl);
}
/* occupancy update: place p (occ already set) */
static inline void occupy(int p){
  for(int i=0;i<7;i++){
    int c=plc[p][i]; occ[c]=1;
    for(int q=0;q<cellcnt[c];q++){int pp=cellpl[c][q]; for(int j=0;j<7;j++) cnt[plc[pp][j]]--;}
  }
}
static inline void unoccupy(int p){
  for(int i=0;i<7;i++){
    int c=plc[p][i]; occ[c]=0;
    for(int q=0;q<cellcnt[c];q++){int pp=cellpl[c][q]; for(int j=0;j<7;j++) cnt[plc[pp][j]]++;}
  }
}
void reset(){
  for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
}
/* MRV greedy, fills board, returns pieces; holes tracked */
int greedy(){
  nsol=0;
  while(1){
    int bestc=-1,bv=1<<30;
    for(int c=0;c<NC;c++) if(!occ[c] && cnt[c]<bv){bv=cnt[c];bestc=c; if(bv==0)break;}
    if(bestc<0) break;
    if(bv==0){ occupy_single: ;
      /* mark as hole */
      occ[bestc]=1;
      for(int q=0;q<cellcnt[bestc];q++){int pp=cellpl[bestc][q];for(int j=0;j<7;j++)cnt[plc[pp][j]]--;}
      continue;
    }
    /* collect valid placements covering bestc */
    int cand[400]; int nc=0;
    for(int q=0;q<cellcnt[bestc];q++){
      int p=cellpl[bestc][q]; int ok=1;
      for(int j=0;j<7;j++) if(occ[plc[p][j]]){ok=0;break;}
      if(ok) cand[nc++]=p;
    }
    if(nc==0){ goto occupy_single; }
    int p=cand[rnd(nc)];
    occupy(p); solpl[nsol++]=p;
  }
  return nsol;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):30.0;
  clock_t t0=clock();
  setup();
  nbest=0; int it=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    reset(); int r=greedy();
    if(r>nbest){nbest=r;memcpy(bestpl,solpl,sizeof(int)*r);fprintf(stderr,"it %d best %d\n",it,nbest);}
  }
  fprintf(stderr,"runs %d best %d\n",it,nbest);
  FILE*f=fopen("best2.txt","w");
  for(int i=0;i<nbest;i++){for(int j=0;j<7;j++){int c=plc[bestpl[i]][j];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
  fclose(f);
  return 0;
}

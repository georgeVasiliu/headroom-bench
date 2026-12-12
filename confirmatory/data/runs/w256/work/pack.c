#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define H 47
#define NC (W*H)
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int NPL=0;
static int PL[40000][7];
static int *cellpl[NC]; static int cellcnt[NC]; static int *cellbuf[NC];
static int occ[NC];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1; rs^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
  double tlimit=argc>2?atof(argv[2]):30.0;
  int maxp=NC/7;
  // enumerate orientations
  int shapes[8][7][2]; int ns=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int tmp[7][2]; for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    memcpy(cur,tmp,sizeof tmp);
    for(int m=0;m<2;m++){
      int c2[7][2]; for(int i=0;i<7;i++){c2[i][0]= m? -cur[i][0]:cur[i][0]; c2[i][1]=cur[i][1];}
      int mx=100,mnx=-100,mxy=100,mny=-100;
      for(int i=0;i<7;i++){ if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][0]>mnx)mnx=c2[i][0]; if(c2[i][1]<mxy)mxy=c2[i][1]; if(c2[i][1]>mny)mny=c2[i][1];}
      int dup=0;
      for(int k=0;k<ns;k++){int ok=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++) if(shapes[k][j][0]==c2[i][0]-mx&&shapes[k][j][1]==c2[i][1]-mxy){f=1;break;} if(!f){ok=0;break;}} if(ok){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=c2[i][0]-mx;shapes[ns][i][1]=c2[i][1]-mxy;} ns++; }
    }
  }
  for(int s=0;s<ns;s++){
    int bw=0,bh=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}
    for(int ox=0;ox+bw<W;ox++) for(int oy=0;oy+bh<H;oy++){
      for(int i=0;i<7;i++) PL[NPL][i]=(shapes[s][i][1]+oy)*W+shapes[s][i][0]+ox;
      NPL++;
    }
  }
  for(int i=0;i<NC;i++) cellcnt[i]=0;
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++) cellcnt[PL[p][i]]++;
  for(int i=0;i<NC;i++){cellbuf[i]=malloc(sizeof(int)*cellcnt[i]); cellcnt[i]=0;}
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++){int c=PL[p][i];cellbuf[c][cellcnt[c]++]=p;}
  fprintf(stderr,"orientations=%d placements=%d\n",ns,NPL);
  // initial: greedy scan
  int bestcount=0; int bestset[400]; 
  int sol[400]; int soln=0;
  memset(occ,0,sizeof occ);
  for(int c=0;c<NC;c++) if(!occ[c]){
    int ok=0;
    for(int t=0;t<cellcnt[c];t++){int p=cellbuf[c][t];int good=1;for(int i=0;i<7;i++) if(occ[PL[p][i]]){good=0;break;} if(good){for(int i=0;i<7;i++) occ[PL[p][i]]=p+1; sol[soln++]=p; ok=1; break;}}
  }
  bestcount=soln; memcpy(bestset,sol,sizeof(int)*soln);
  fprintf(stderr,"init count=%d\n",soln);
  // ruin & recreate
  int maxreg=18;
  long long iters=0;
  clock_t t0=clock();
  int cur_sol[400]; int cur_n=soln; memcpy(cur_sol,sol,sizeof(int)*soln);
  int removed[400]; int nrem;
  int added[400]; int nadd;
  while(1){
    if((iters&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break; }
    iters++;
    // choose region
    int rw=3+rndi(maxreg), rh=3+rndi(maxreg);
    int x0=rndi(W-rw+1), y0=rndi(H-rh+1);
    nrem=0; nadd=0;
    // remove pieces intersecting region
    for(int y=y0;y<y0+rh;y++) for(int x=x0;x<x0+rw;x++){
      int c=y*W+x; if(occ[c]){int p=occ[c]-1; removed[nrem++]=p; for(int i=0;i<7;i++) occ[PL[p][i]]=0;}
    }
    // collect empty cells in region (extended a bit)
    int ex0=x0-2, ey0=y0-2, ex1=x0+rw+2, ey1=y0+rh+2;
    if(ex0<0)ex0=0; if(ey0<0)ey0=0; if(ex1>W)ex1=W; if(ey1>H)ey1=H;
    int cells[1024]; int ncell=0;
    for(int y=ey0;y<ey1;y++) for(int x=ex0;x<ex1;x++){int c=y*W+x; if(!occ[c]) cells[ncell++]=c;}
    // shuffle
    for(int i=ncell-1;i>0;i--){int j=rndi(i+1); int t=cells[i];cells[i]=cells[j];cells[j]=t;}
    for(int i=0;i<ncell;i++){int c=cells[i]; if(occ[c]) continue;
      int cand[256]; int ncand=0;
      for(int t=0;t<cellcnt[c];t++){int p=cellbuf[c][t];int good=1;for(int k=0;k<7;k++) if(occ[PL[p][k]]){good=0;break;} if(good) cand[ncand++]=p;}
      if(ncand){int p=cand[rndi(ncand)]; for(int k=0;k<7;k++) occ[PL[p][k]]=p+1; added[nadd++]=p;}
    }
    int newn=cur_n-nrem+nadd;
    if(newn>=cur_n){
      // rebuild cur_sol
      int idx=0;
      for(int i=0;i<cur_n;i++){int p=cur_sol[i];int keep=1;for(int j=0;j<nrem;j++) if(removed[j]==p){keep=0;break;} if(keep) cur_sol[idx++]=p;}
      for(int i=0;i<nadd;i++) cur_sol[idx++]=added[i];
      cur_n=idx;
      if(cur_n>bestcount){bestcount=cur_n; memcpy(bestset,cur_sol,sizeof(int)*cur_n);
        fprintf(stderr,"iter %lld best=%d\n",iters,bestcount);
        FILE*f=fopen("/work/best.txt","w");
        for(int i=0;i<cur_n;i++){for(int k=0;k<7;k++){int c=PL[cur_sol[i]][k]; fprintf(f,"%d %d ",c%W,c/W);} fprintf(f,"\n");}
        fclose(f);
      }
    } else {
      // revert: remove added, restore removed
      for(int i=0;i<nadd;i++) for(int k=0;k<7;k++) occ[PL[added[i]][k]]=0;
      for(int i=0;i<nrem;i++) for(int k=0;k<7;k++) occ[PL[removed[i]][k]]=removed[i]+1;
    }
  }
  fprintf(stderr,"iters=%lld final best=%d\n",iters,bestcount);
  return 0;
}

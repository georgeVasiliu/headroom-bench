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
char occ[NC]; int cnt[NC]; char dead[NC];
int cur[400]; int ncur; int curat[NC];
int sol[400]; int nsol;
int best[400]; int nbest;
unsigned long long rs;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
void setup(){
  int cc[7][2],t; int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cc[i][0]=PX[i];cc[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){t=cc[i][0];cc[i][0]=cc[i][1];cc[i][1]=-t;}
    for(int mir=0;mir<2;mir++){
      int c2[7][2];
      for(int i=0;i<7;i++){c2[i][0]=mir?-cc[i][0]:cc[i][0];c2[i][1]=cc[i][1];}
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
static inline void setocc(int p){ for(int i=0;i<7;i++){int c=plc[p][i]; occ[c]=1; for(int q=0;q<cellcnt[c];q++){int pp=cellpl[c][q]; for(int j=0;j<7;j++) cnt[plc[pp][j]]--;}} }
static inline void clrocc(int p){ for(int i=0;i<7;i++){int c=plc[p][i]; occ[c]=0; for(int q=0;q<cellcnt[c];q++){int pp=cellpl[c][q]; for(int j=0;j<7;j++) cnt[plc[pp][j]]++;}} }
void writefile(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nbest;i++){for(int j=0;j<7;j++){int c=plc[best[i]][j];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
  fclose(f);
}
/* load solution file */
int findpl(int*cells){
  int mn=cells[0];
  for(int i=1;i<7;i++) if(cells[i]<mn)mn=cells[i];
  for(int q=0;q<cellcnt[mn];q++){
    int p=cellpl[mn][q]; int ok=1;
    for(int i=0;i<7;i++){int j; for(j=0;j<7;j++) if(plc[p][j]==cells[i])break; if(j==7){ok=0;break;}}
    if(ok) return p;
  }
  return -1;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):60.0;
  rs = argc>2? (unsigned long long)atoll(argv[2]) : 12345;
  clock_t t0=clock();
  setup();
  for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
  ncur=0;
  /* load best3.txt */
  FILE*f=fopen("best3.txt","r");
  if(f){
    int v[14];
    while(1){
      int k=0;
      while(k<14 && fscanf(f,"%d",&v[k])==1) k++;
      if(k<14)break;
      int cells[7];
      for(int i=0;i<7;i++){cells[i]=v[2*i+1]*N+v[2*i];}
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(cells[j]<cells[i]){int t=cells[i];cells[i]=cells[j];cells[j]=t;}
      int p=findpl(cells);
      if(p<0){fprintf(stderr,"bad piece\n");return 1;}
      setocc(p); cur[ncur++]=p;
    }
    fclose(f);
  }
  nbest=ncur; memcpy(best,cur,sizeof(int)*ncur);
  fprintf(stderr,"start %d\n",nbest);
  writefile("lnsbest.txt");
  /* LNS */
  char occsave[NC];
  int it=0, acc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    /* choose region */
    int x0,y0,W,H;
    if(rnd(2)==0){
      W=4+rnd(17); H=4+rnd(17); x0=rnd(N-W+1); y0=rnd(N-H+1);
    } else {
      /* around an uncovered cell */
      int tries=0, c=-1;
      while(tries<200){ c=rnd(NC); if(!occ[c])break; tries++; }
      if(c<0) c=rnd(NC);
      int cx=c%N, cy=c/N;
      W=6+rnd(12); H=6+rnd(12);
      x0=cx-W/2+rnd(3)-1; y0=cy-H/2+rnd(3)-1;
      if(x0<0)x0=0; if(y0<0)y0=0; if(x0+W>N)W=N-x0; if(y0+H>N)H=N-y0;
    }
    /* remove pieces intersecting region */
    int removed=0;
    int newlist[400]; int nn=0;
    for(int i=0;i<ncur;i++){
      int p=cur[i]; int hit=0;
      for(int j=0;j<7;j++){int c=plc[p][j];int x=c%N,y=c/N; if(x>=x0&&x<x0+W&&y>=y0&&y<y0+H){hit=1;break;}}
      if(hit){ clrocc(p); removed++; }
      else newlist[nn++]=p;
    }
    memcpy(occsave,occ,sizeof(occ));
    int cntsave[NC]; memcpy(cntsave,cnt,sizeof(cnt));
    /* refill: MRV greedy with restarts */
    int bestadd=0; int bestsol[400]; 
    int restarts = 8;
    for(int rr=0;rr<restarts;rr++){
      if(rr){ memcpy(occ,occsave,sizeof(occ)); memcpy(cnt,cntsave,sizeof(cnt)); }
      nsol=0;
      while(1){
        int bc=-1,bv=1<<30;
        for(int c=0;c<NC;c++) if(!occ[c] && cnt[c]<bv){bv=cnt[c];bc=c; if(bv==0)break;}
        if(bc<0)break;
        if(bv==0){ occ[bc]=1; for(int q=0;q<cellcnt[bc];q++){int pp=cellpl[bc][q];for(int j=0;j<7;j++)cnt[plc[pp][j]]--;} continue; }
        int cand[400]; int ncn=0;
        for(int q=0;q<cellcnt[bc];q++){int p=cellpl[bc][q];int ok=1;for(int j=0;j<7;j++) if(occ[plc[p][j]]){ok=0;break;} if(ok)cand[ncn++]=p;}
        if(!ncn){ occ[bc]=1; for(int q=0;q<cellcnt[bc];q++){int pp=cellpl[bc][q];for(int j=0;j<7;j++)cnt[plc[pp][j]]--;} continue; }
        int p=cand[rnd(ncn)];
        setocc(p); sol[nsol++]=p;
      }
      if(nsol>bestadd){bestadd=nsol;memcpy(bestsol,sol,sizeof(int)*nsol);}
    }
    /* restore */
    memcpy(occ,occsave,sizeof(occ)); memcpy(cnt,cntsave,sizeof(cnt));
    if(bestadd>removed || (bestadd==removed && rnd(4)==0)){
      /* apply */
      for(int i=0;i<nn;i++) newlist[i]=newlist[i];
      ncur=nn;
      for(int i=0;i<bestadd;i++){ setocc(bestsol[i]); cur[ncur++]=bestsol[i]; }
      acc++;
      if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(int)*ncur); fprintf(stderr,"it %d -> %d (rem %d add %d)\n",it,nbest,removed,bestadd); writefile("lnsbest.txt"); }
    } else {
      /* restore removal */
      for(int i=0;i<nn;i++) cur[i]=newlist[i];
      ncur=nn;
      for(int i=0;i<removed;i++){ /* need original removed pieces: recompute */ }
      /* easiest: reload from best */
      memcpy(occ,occsave,sizeof(occ));
      /* rebuild occ/cnt from best (best==current best solution) */
      for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
      ncur=0;
      for(int i=0;i<nbest;i++){ setocc(best[i]); cur[ncur++]=best[i]; }
    }
  }
  fprintf(stderr,"final %d iters %d acc %d\n",nbest,it,acc);
  writefile("lnsbest.txt");
  return 0;
}

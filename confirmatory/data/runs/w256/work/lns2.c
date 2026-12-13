#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define H 47
#define NC (W*H)
#define MAXP 17000
static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};
int NPL=0;
static int PL[MAXP][7];
static int cstart[NC+1]; static int clist[MAXP*7];
static int occ[NC], cnt[NC], blocked[MAXP];
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd()%(unsigned)n);}
static int sol[400][7]; static int soln=0;
static int bestn=0; static int bestsol[400][7];
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestn;i++){for(int k=0;k<7;k++) fprintf(f,"%d %d ",bestsol[i][k]%W,bestsol[i][k]/W); fprintf(f,"\n");}
  fclose(f);
}
static void recompute(){
  for(int p=0;p<NPL;p++){int b=0;for(int k=0;k<7;k++) if(occ[PL[p][k]]) b++; blocked[p]=b;}
  for(int c=0;c<NC;c++) cnt[c]=0;
  for(int p=0;p<NPL;p++) if(!blocked[p]) for(int k=0;k<7;k++) cnt[PL[p][k]]++;
}
static inline void blockcell(int c){
  occ[c]=1;
  for(int t=cstart[c];t<cstart[c+1];t++){int p=clist[t]; if(blocked[p]++==0){for(int k=0;k<7;k++){int d=PL[p][k]; if(!occ[d]) cnt[d]--;}}}
}
int main(int argc,char**argv){
  rs^=(unsigned long long)(argc>1?atoi(argv[1]):1)*0x9E3779B97F4A7C15ULL;
  double tlimit=argc>2?atof(argv[2]):5.0;
  int shapes[8][7][2]; int ns=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    int tmp[7][2]; for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    memcpy(cur,tmp,sizeof tmp);
    for(int m=0;m<2;m++){
      int c2[7][2]; for(int i=0;i<7;i++){c2[i][0]= m? -cur[i][0]:cur[i][0]; c2[i][1]=cur[i][1];}
      int mnx=100,mny=100; for(int i=0;i<7;i++){if(c2[i][0]<mnx)mnx=c2[i][0];if(c2[i][1]<mny)mny=c2[i][1];}
      int dup=0;
      for(int k=0;k<ns;k++){int ok=1;for(int i=0;i<7;i++){int f=0;for(int j=0;j<7;j++) if(shapes[k][j][0]==c2[i][0]-mnx&&shapes[k][j][1]==c2[i][1]-mny){f=1;break;} if(!f){ok=0;break;}} if(ok){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=c2[i][0]-mnx;shapes[ns][i][1]=c2[i][1]-mny;} ns++; }
    }
  }
  for(int s=0;s<ns;s++){
    int bw=0,bh=0; for(int i=0;i<7;i++){if(shapes[s][i][0]>bw)bw=shapes[s][i][0];if(shapes[s][i][1]>bh)bh=shapes[s][i][1];}
    for(int oy=0;oy+bh<H;oy++) for(int ox=0;ox+bw<W;ox++){
      for(int i=0;i<7;i++) PL[NPL][i]=(shapes[s][i][1]+oy)*W+shapes[s][i][0]+ox;
      NPL++;
    }
  }
  int tc[NC]; memset(tc,0,sizeof tc);
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++) tc[PL[p][i]]++;
  cstart[0]=0; for(int i=0;i<NC;i++) cstart[i+1]=cstart[i]+tc[i];
  memset(tc,0,sizeof tc);
  for(int p=0;p<NPL;p++) for(int i=0;i<7;i++){int c=PL[p][i]; clist[cstart[c]+tc[c]++]=p;}
  // load solution
  FILE*f=fopen("/work/solution.txt","r");
  int v[14];
  while(1){ int got=0; for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1){got=1;break;} }
    if(got) break;
    for(int i=0;i<7;i++) sol[soln][i]=v[2*i+1]*W+v[2*i];
    soln++; if(soln>=400) break; }
  fclose(f);
  fprintf(stderr,"loaded %d pieces\n",soln);
  bestn=soln; memcpy(bestsol,sol,sizeof(sol));
  memset(occ,0,sizeof occ);
  for(int i=0;i<soln;i++) for(int k=0;k<7;k++) occ[sol[i][k]]=1;
  recompute();
  clock_t t0=clock();
  long long iters=0;
  int removed[400]; int nrem;
  int added[400]; int nadd;
  int addedcells[400*7]; int ncells; int holecells[300]; int nholes;
  while(1){
    if((iters&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) break;
    iters++;
    int rw=8+rndi(13), rh=8+rndi(13);
    int x0=rndi(W-rw+1), y0=rndi(H-rh+1);
    nrem=0; nadd=0; ncells=0; nholes=0;
    for(int y=y0;y<y0+rh;y++) for(int x=x0;x<x0+rw;x++){
      int c=y*W+x; if(occ[c]){int p=occ[c]-1; removed[nrem++]=p; for(int k=0;k<7;k++) occ[PL[p][k]]=0;}
    }
    recompute();
    int cells[600]; int ncell=0;
    for(int y=y0;y<y0+rh;y++) for(int x=x0;x<x0+rw;x++){int c=y*W+x; if(!occ[c]) cells[ncell++]=c;}
    for(int i=ncell-1;i>0;i--){int j=rndi(i+1);int t=cells[i];cells[i]=cells[j];cells[j]=t;}
    int holes=0;
    for(;;){
      int bc=-1,bv=1000;
      for(int i=0;i<ncell;i++){int c=cells[i]; if(occ[c]) continue; if(cnt[c]<bv){bv=cnt[c];bc=c; if(bv==0) break;}}
      if(bc<0) break;
      if(bv==0){ blockcell(bc); holes++; holecells[nholes++]=bc; if(holes>60) break; continue; }
      int cand[80]; int ncan=0;
      for(int t=cstart[bc];t<cstart[bc+1];t++){int p=clist[t]; if(blocked[p]) continue; if(ncan<80) cand[ncan++]=p;}
      int bsc=-1,bp=cand[0];
      for(int ci=0;ci<ncan;ci++){int pp=cand[ci]; int sc=0; for(int k=0;k<7;k++){int d=PL[pp][k]; if(cnt[d]==1) sc+=4; else if(cnt[d]==2) sc+=1;} if(sc>bsc||(sc==bsc&&rndi(2))){bsc=sc;bp=pp;}}
      for(int k=0;k<7;k++) blockcell(PL[bp][k]);
      added[nadd++]=bp; for(int k=0;k<7;k++) addedcells[ncells++]=PL[bp][k];
    }
    for(int i=0;i<nholes;i++) occ[holecells[i]]=0;
    int newn=soln-nrem+nadd;
    if(newn>=soln){
      int idx=0;
      for(int i=0;i<soln;i++){int p=sol[i][0]; int keep=1;
        // check if this piece was removed: compare cell sets
        for(int j=0;j<nrem;j++){int q=removed[j]; int same=1; for(int k=0;k<7;k++) if(PL[q][k]!=sol[i][k]){same=0;break;} if(same){keep=0;break;}}
        if(keep){ for(int k=0;k<7;k++) sol[idx][k]=sol[i][k]; idx++; } }
      for(int i=0;i<nadd;i++){ for(int k=0;k<7;k++) sol[idx][k]=PL[added[i]][k]; idx++; }
      soln=idx;
      if(soln>bestn){bestn=soln; memcpy(bestsol,sol,sizeof(sol)); save("/work/lns_best.txt");
        fprintf(stderr,"iter %lld best=%d\n",iters,bestn);}
    } else {
      for(int i=0;i<ncells;i++) occ[addedcells[i]]=0;
      for(int i=0;i<nrem;i++) for(int k=0;k<7;k++) occ[PL[removed[i]][k]]=1;
      recompute();
    }
  }
  fprintf(stderr,"iters=%lld best=%d\n",iters,bestn);
  save("/work/lns_best.txt");
  return 0;
}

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
int cur[400]; int ncur;
int cursave[400]; int ncursave;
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
void writefile(const char*fn,int*b,int nb){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<nb;i++){for(int j=0;j<7;j++){int c=plc[b[i]][j];fprintf(f,"%d %d ",c%N,c/N);}fprintf(f,"\n");}
  fclose(f);
}
/* pattern: 14 pieces as (orientation index, dx, dy) */
int PTO[14]={4,5,5,4,4,5,4,5,4,5,4,5,5,4};
int PTX[14]={-7,-3,-7,-4,-3,-6,-6,-2,-2,-5,-5,-4,-8,-8};
int PTY[14]={-14,-13,-15,-16,-12,-11,-10,-9,-8,-7,-6,-3,-5,-4};
/* MRV greedy fill over free cells; returns count, fills sol[] */
int greedfill(){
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
  return nsol;
}
int checkvalid(const char*tag,int*nlist,int n){
  char seen[NC]; memset(seen,0,sizeof(seen)); int bad=0,dup=0;
  for(int i=0;i<n;i++){
    int p=nlist[i];
    if(p<0||p>=npl){bad++;continue;}
    for(int j=0;j<7;j++){int c=plc[p][j]; if(seen[c])dup++; seen[c]=1;}
  }
  /* compare with occ */
  int mism=0; for(int c=0;c<NC;c++) if(seen[c]!=occ[c])mism++;
  if(bad||dup||mism) fprintf(stderr,"CHECK %s n=%d bad=%d dupcells=%d mism=%d\n",tag,n,bad,dup,mism);
  return bad+dup+mism;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):60.0;
  rs=argc>2?(unsigned long long)atoll(argv[2]):12345;
  clock_t t0=clock();
  setup();
  /* ---------- build initial solution from periodic pattern ---------- */
  int bestinit=0; int initpl[400];
  for(int mir=0;mir<2;mir++)for(int ox=0;ox<7;ox++)for(int oy=0;oy<14;oy++){
    for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
    ncur=0;
    for(int i=-1;i<=8;i++)for(int j=-1;j<=5;j++){
      int bx=ox+7*i, by=oy+14*j;
      for(int f=0;f<14;f++){
        int cells[7]; int ok=1;
        for(int c=0;c<7;c++){
          int x=shp[PTO[f]][c][0]+PTX[f], y=shp[PTO[f]][c][1]+PTY[f];
          if(mir) x=-x;
          x+=bx; y+=by;
          if(x<0||x>=N||y<0||y>=N){ok=0;break;}
          cells[c]=y*N+x;
        }
        if(!ok) continue;
        int ov=0;
        for(int c=0;c<7;c++) if(occ[cells[c]] || cells[c]==cells[(c+1)%7]&&0){ov=1;break;}
        if(ov) continue;
        for(int c=0;c<7;c++) if(occ[cells[c]]){ov=1;break;}
        if(ov) continue;
        for(int i2=0;i2<6;i2++)for(int j2=i2+1;j2<7;j2++) if(cells[j2]<cells[i2]){int t=cells[i2];cells[i2]=cells[j2];cells[j2]=t;}
        int p=findpl(cells);
        if(p<0) continue;
        setocc(p); cur[ncur++]=p;
      }
    }
    int npat=ncur;
    char occ0[NC]; memcpy(occ0,occ,sizeof(occ));
    int c0[NC]; memcpy(c0,cnt,sizeof(cnt));
    int bf=0; int bsol[400];
    int tries=25;
    for(int tr=0;tr<tries;tr++){
      if(tr){memcpy(occ,occ0,sizeof(occ));memcpy(cnt,c0,sizeof(cnt));}
      int r=greedfill();
      if(r>bf){bf=r;memcpy(bsol,sol,sizeof(int)*r);}
    }
    memcpy(occ,occ0,sizeof(occ)); memcpy(cnt,c0,sizeof(cnt));
    int tot=npat+bf;
    if(tot>bestinit){
      bestinit=tot;
      for(int i=0;i<npat;i++) initpl[i]=cur[i];
      for(int i=0;i<bf;i++) initpl[npat+i]=bsol[i];
      fprintf(stderr,"init mir%d off(%d,%d) pat %d fill %d tot %d\n",mir,ox,oy,npat,bf,tot);
    }
  }
  /* restore best init */
  for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
  ncur=0;
  for(int i=0;i<bestinit;i++){setocc(initpl[i]);cur[ncur++]=initpl[i];}
  nbest=ncur; memcpy(best,cur,sizeof(int)*ncur);
  checkvalid("init",best,nbest);
  fprintf(stderr,"INITIAL %d  (%.1fs)\n",nbest,(double)(clock()-t0)/CLOCKS_PER_SEC);
  writefile("solution.txt",best,nbest);
  /* ---------- LNS ---------- */
  int it=0,acc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    int x0,y0,W,H;
    if(rnd(2)==0){ W=4+rnd(17); H=4+rnd(17); x0=rnd(N-W+1); y0=rnd(N-H+1); }
    else {
      int tries=0,c=-1;
      while(tries<200){c=rnd(NC); if(!occ[c])break; tries++;}
      if(c<0)c=rnd(NC);
      int cx=c%N, cy=c/N;
      W=6+rnd(12); H=6+rnd(12);
      x0=cx-W/2+rnd(3)-1; y0=cy-H/2+rnd(3)-1;
      if(x0<0)x0=0; if(y0<0)y0=0; if(x0+W>N)W=N-x0; if(y0+H>N)H=N-y0;
    }
    ncursave=ncur; memcpy(cursave,cur,sizeof(int)*ncur);
    int removed=0; int nn=0; int newlist[400];
    for(int i=0;i<ncur;i++){
      int p=cur[i]; int hit=0;
      for(int j=0;j<7;j++){int c=plc[p][j];int x=c%N,y=c/N; if(x>=x0&&x<x0+W&&y>=y0&&y<y0+H){hit=1;break;}}
      if(hit){clrocc(p);removed++;} else newlist[nn++]=p;
    }
    char occ0[NC]; memcpy(occ0,occ,sizeof(occ));
    int c0[NC]; memcpy(c0,cnt,sizeof(cnt));
    int bestadd=0; int bsol[400];
    int restarts = 8;
    for(int rr=0;rr<restarts;rr++){
      if(rr){memcpy(occ,occ0,sizeof(occ));memcpy(cnt,c0,sizeof(cnt));}
      int r=greedfill();
      if(r>bestadd){bestadd=r;memcpy(bsol,sol,sizeof(int)*r);}
    }
    memcpy(occ,occ0,sizeof(occ)); memcpy(cnt,c0,sizeof(cnt));
    if(bestadd>=removed){
      ncur=nn;
      for(int i=0;i<bestadd;i++){setocc(bsol[i]);cur[ncur++]=bsol[i];}
      acc++;
      if(ncur>nbest){
        nbest=ncur; memcpy(best,cur,sizeof(int)*ncur); checkvalid("acc",cur,ncur);
        fprintf(stderr,"it %d -> %d (rem %d add %d) %.1fs\n",it,nbest,removed,bestadd,(double)(clock()-t0)/CLOCKS_PER_SEC);
        writefile("solution.txt",best,nbest);
      }
    } else {
      for(int i=0;i<NC;i++){occ[i]=0;cnt[i]=cellcnt[i];}
      ncur=ncursave;
      for(int i=0;i<ncursave;i++){cur[i]=cursave[i];setocc(cursave[i]);}
    }
  }
  fprintf(stderr,"FINAL %d iters %d acc %d\n",nbest,it,acc);
  writefile("solution.txt",best,nbest);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};

int no; /* number of orientations */
int shp[8][7][2];
int npl; int plc[40000][7]; int plo[40000];
int cellcnt[NC]; int cellpl[NC][600];
char occ[NC];
int solpl[400]; int nsol;
int bestpl[400]; int nbest;
int holes[8]; int nholes;
int maxholes;

unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

void setup(){
  /* enumerate orientations */
  int cur[7][2], t;
  int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    /* rotate: (x,y)->(y,-x) */
    for(int i=0;i<7;i++){t=cur[i][0];cur[i][0]=cur[i][1];cur[i][1]=-t;}
    for(int mir=0;mir<2;mir++){
      int c2[7][2];
      for(int i=0;i<7;i++){c2[i][0]= mir? -cur[i][0]:cur[i][0]; c2[i][1]=cur[i][1];}
      int mnx=1000,mny=1000;
      for(int i=0;i<7;i++){if(c2[i][0]<mnx)mnx=c2[i][0];if(c2[i][1]<mny)mny=c2[i][1];}
      int norm[7][2];
      for(int i=0;i<7;i++){norm[i][0]=c2[i][0]-mnx;norm[i][1]=c2[i][1]-mny;}
      /* sort cells */
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(norm[j][0]<norm[i][0]||(norm[j][0]==norm[i][0]&&norm[j][1]<norm[i][1])){
        t=norm[i][0];norm[i][0]=norm[j][0];norm[j][0]=t;
        t=norm[i][1];norm[i][1]=norm[j][1];norm[j][1]=t;}
      int dup=0;
      for(int k=0;k<nseen;k++){int same=1;for(int i=0;i<7;i++) if(seen[k][i][0]!=norm[i][0]||seen[k][i][1]!=norm[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=norm[i][0];seen[nseen][i][1]=norm[i][1];} nseen++; }
    }
  }
  no=nseen;
  for(int k=0;k<no;k++)for(int i=0;i<7;i++){shp[k][i][0]=seen[k][i][0];shp[k][i][1]=seen[k][i][1];}
  /* placements */
  npl=0;
  for(int k=0;k<no;k++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shp[k][i][0]>mw)mw=shp[k][i][0];if(shp[k][i][1]>mh)mh=shp[k][i][1];}
    for(int dy=0;dy+mh<N;dy++)for(int dx=0;dx+mw<N;dx++){
      int ok=1;
      for(int i=0;i<7;i++){
        int x=dx+shp[k][i][0], y=dy+shp[k][i][1];
        plc[npl][i]=y*N+x;
      }
      /* sort cells ascending */
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(plc[npl][j]<plc[npl][i]){t=plc[npl][i];plc[npl][i]=plc[npl][j];plc[npl][j]=t;}
      plo[npl]=k;
      npl++;
    }
  }
  for(int i=0;i<NC;i++)cellcnt[i]=0;
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=plc[p][i];cellpl[c][cellcnt[c]++]=p;}
  fprintf(stderr,"orientations %d placements %d\n",no,npl);
}

/* ---------- region fill with DFS ---------- */
int regcells[NC]; int nreg;
int regocc[NC]; /* 1 = occupied by fixed piece or outside */
int regpl_list[NC]; int *regpls[NC]; int regplcnt[NC];
int rbest[400]; int nrbest;
int dfsnodes, dfslimit;
int curreg[400]; int ncurreg;

int dfs(int start, int cnt){
  if(dfsnodes++>dfslimit) return -1; /* abort */
  int i;
  for(i=start;i<nreg;i++) if(!regocc[regcells[i]]) break;
  if(i>=nreg){
    if(cnt>nrbest){nrbest=cnt; memcpy(rbest,curreg,sizeof(int)*cnt);}
    return 1;
  }
  int c=regcells[i];
  /* try placements */
  int *ls=regpls[c]; int n=regplcnt[c];
  /* random order: start at random offset */
  int off = (n>1)? rnd(n):0;
  int improved=0;
  for(int q=0;q<n;q++){
    int p=ls[(q+off)%n];
    int ok=1;
    for(int j=0;j<7;j++) if(regocc[plc[p][j]]){ok=0;break;}
    if(!ok) continue;
    for(int j=0;j<7;j++) regocc[plc[p][j]]=1;
    curreg[cnt]=p;
    int r=dfs(i+1,cnt+1);
    for(int j=0;j<7;j++) regocc[plc[p][j]]=0;
    if(r<0) return -1;
  }
  /* leave as hole */
  regocc[c]=2;
  int r=dfs(i+1,cnt);
  regocc[c]=0;
  return 0;
}

int main(int argc,char**argv){
  double tl = argc>1? atof(argv[1]) : 30.0;
  clock_t t0=clock();
  setup();
  /* initial full greedy */
  nbest=0;
  for(int attempt=0;attempt<200;attempt++){
    memset(occ,0,sizeof(occ));
    nsol=0;
    for(int c=0;c<NC;c++){
      if(occ[c]) continue;
      int cand[600]; int ncand=0;
      for(int q=0;q<cellcnt[c];q++){
        int p=cellpl[c][q];
        if(plc[p][0]!=c) continue; /* c must be min cell */
        int ok=1;
        for(int j=1;j<7;j++) if(occ[plc[p][j]]){ok=0;break;}
        if(ok) cand[ncand++]=p;
      }
      if(ncand){
        int p=cand[rnd(ncand)];
        for(int j=0;j<7;j++) occ[plc[p][j]]=1;
        solpl[nsol++]=p;
      }
    }
    if(nsol>nbest){nbest=nsol;memcpy(bestpl,solpl,sizeof(int)*nsol);}
  }
  fprintf(stderr,"initial greedy best %d\n",nbest);
  /* ruin & recreate */
  int iter=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    iter++;
    /* choose region */
    int W=6+rnd(12), H=6+rnd(12);
    if(W>N)W=N; if(H>N)H=N;
    int x0=rnd(N-W+1), y0=rnd(N-H+1);
    /* occupied map from best solution */
    memset(occ,0,sizeof(occ));
    for(int i=0;i<nbest;i++)for(int j=0;j<7;j++) occ[plc[bestpl[i]][j]]=1;
    /* remove pieces fully inside region */
    int kept[400]; int nk=0;
    for(int i=0;i<nbest;i++){
      int inside=1;
      for(int j=0;j<7;j++){int c=plc[bestpl[i]][j];int x=c%N,y=c/N; if(x<x0||x>=x0+W||y<y0||y>=y0+H){inside=0;break;}}
      if(!inside) kept[nk++]=bestpl[i];
    }
    /* build region */
    memset(regocc,0,sizeof(regocc));
    for(int i=0;i<nk;i++)for(int j=0;j<7;j++) regocc[plc[kept[i]][j]]=1;
    nreg=0;
    for(int y=y0;y<y0+H;y++)for(int x=x0;x<x0+W;x++){int c=y*N+x; if(!regocc[c]) regcells[nreg++]=c;}
    /* candidates: placements fully inside region */
    for(int i=0;i<nreg;i++){
      int c=regcells[i]; int cnt=0;
      for(int q=0;q<cellcnt[c];q++){
        int p=cellpl[c][q]; int ok=1;
        for(int j=0;j<7;j++){int cc=plc[p][j];int x=cc%N,y=cc/N; if(x<x0||x>=x0+W||y<y0||y>=y0+H){ok=0;break;}}
        if(ok) regpl_list[cnt++]=p;
      }
      regplcnt[c]=cnt; regpls[c]=NULL;
    }
    /* allocate static buffers: use a big static array */
    static int buf[NC][200]; 
    for(int i=0;i<nreg;i++){int c=regcells[i];regpls[c]=buf[i];}
    for(int i=0;i<nreg;i++){int c=regcells[i];int cnt=0;
      for(int q=0;q<cellcnt[c];q++){int p=cellpl[c][q];int ok=1;
        for(int j=0;j<7;j++){int cc=plc[p][j];int x=cc%N,y=cc/N; if(x<x0||x>=x0+W||y<y0||y>=y0+H){ok=0;break;}}
        if(ok) buf[i][cnt++]=p;}
      regplcnt[c]=cnt;}
    nrbest=0; dfsnodes=0; dfslimit=3000;
    dfs(0,0);
    if(nrbest>0){
      int tot=nk+nrbest;
      if(tot>nbest){
        memcpy(bestpl,kept,sizeof(int)*nk);
        memcpy(bestpl+nk,rbest,sizeof(int)*nrbest);
        nbest=tot;
        fprintf(stderr,"iter %d improved to %d\n",iter,nbest);
      }
    }
  }
  fprintf(stderr,"final %d iters %d\n",nbest,iter);
  /* write file */
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<nbest;i++){
    for(int j=0;j<7;j++){int c=plc[bestpl[i]][j]; fprintf(f,"%d %d ",c%N,c/N);}
    fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}

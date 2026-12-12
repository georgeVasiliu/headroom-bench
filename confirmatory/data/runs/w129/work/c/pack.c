#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 320

static int offs[8][7][6][2];   /* orientation, anchor cell k, other 6 cells, dx,dy */
static int grid[NC];           /* 0 free, >0 slot+1, -1 hole */
static int pcell[MAXP][7];
static int pn, basePn, bestPn, bestDepth, nfree;
static int choice[MAXP][3], bestChoice[MAXP][3];
static long nodeCount, nodeLimit;
static int bestGlobal = 0;
static double tlimit = 60.0;
static clock_t t0;
static unsigned long long rngs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static void build(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shp[8][7][2]; int ns=0;
  /* generate 8 orientations as normalized coordinate sets, dedupe */
  int seen[8][7][2]; int nseen=0;
  int cur[7][2]; memcpy(cur,P,sizeof P);
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int c[7][2];
      for(int i=0;i<7;i++){ c[i][0]=cur[i][0]; c[i][1]=cur[i][1]; }
      if(refl) for(int i=0;i<7;i++) c[i][0]=-c[i][0];
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
      int tmp[7][2];
      for(int i=0;i<7;i++){ tmp[i][0]=c[i][0]-mx; tmp[i][1]=c[i][1]-my; }
      /* sort */
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(tmp[a][1]>tmp[b][1]||(tmp[a][1]==tmp[b][1]&&tmp[a][0]>tmp[b][0])){int u=tmp[a][0],v=tmp[a][1];tmp[a][0]=tmp[b][0];tmp[a][1]=tmp[b][1];tmp[b][0]=u;tmp[b][1]=v;}
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=tmp[i][0]||seen[s][i][1]!=tmp[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ memcpy(seen[nseen],tmp,sizeof tmp); nseen++; }
    }
    /* rotate 90: (x,y)->(y,-x) */
    int nc2[7][2];
    for(int i=0;i<7;i++){ nc2[i][0]=cur[i][1]; nc2[i][1]=-cur[i][0]; }
    memcpy(cur,nc2,sizeof cur);
  }
  ns=nseen;
  for(int o=0;o<ns;o++) for(int k=0;k<7;k++){
    int t=0;
    for(int j=0;j<7;j++) if(j!=k){ offs[o][k][t][0]=seen[o][j][0]-seen[o][k][0]; offs[o][k][t][1]=seen[o][j][1]-seen[o][k][1]; t++; }
  }
  fprintf(stderr,"orientations=%d\n",ns);
}

static int gbestScore=0;

static void save(const char*path){
  static int seen[NC];
  memset(seen,0,sizeof seen);
  FILE*f=fopen(path,"w");
  if(!f) return;
  int cnt=0;
  for(int i=0;i<NC;i++){
    if(grid[i]>0 && !seen[i]){
      int id=grid[i]; int cl[7],m=0;
      for(int j=0;j<NC;j++) if(grid[j]==id){ cl[m++]=j; seen[j]=1; }
      if(m!=7){ fclose(f); return; }
      for(int j=0;j<7;j++){ fprintf(f,"%d %d ",cl[j]%N,cl[j]/N); }
      fprintf(f,"\n"); cnt++;
    }
  }
  fclose(f);
  if(cnt>gbestScore){ gbestScore=cnt; fprintf(stderr,"[t=%.1f] saved %d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,cnt); }
}

static void dfs(int start){
  if(nodeCount++ >= nodeLimit) return;
  int i=start;
  while(i<NC && grid[i]!=0) i++;
  if(i==NC){
    if(pn>bestPn){ bestPn=pn; bestDepth=pn-basePn; memcpy(bestChoice,choice,bestDepth*3*sizeof(int)); }
    return;
  }
  if(pn + nfree/7 <= bestPn) return;
  if(pn>bestPn){ bestPn=pn; bestDepth=pn-basePn; memcpy(bestChoice,choice,bestDepth*3*sizeof(int)); }
  int x=i%N, y=i/N;
  int cand[56][2]; int nc=0;
  for(int o=0;o<8;o++) for(int k=0;k<7;k++){
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}
      if(grid[yy*N+xx]!=0){ok=0;break;}
    }
    if(ok){ cand[nc][0]=o; cand[nc][1]=k; nc++; }
  }
  for(int t=nc-1;t>0;t--){ int r=rnd(t+1); int a=cand[t][0],b=cand[t][1]; cand[t][0]=cand[r][0];cand[t][1]=cand[r][1]; cand[r][0]=a;cand[r][1]=b; }
  for(int t=0;t<nc;t++){
    int o=cand[t][0], k=cand[t][1];
    int cl[7]; cl[0]=i;
    for(int j=0;j<6;j++) cl[j+1]=(y+offs[o][k][j][1])*N + (x+offs[o][k][j][0]);
    int slot=pn;
    for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; }
    pn++; nfree-=7;
    choice[pn-1-basePn][0]=o; choice[pn-1-basePn][1]=k; choice[pn-1-basePn][2]=i;
    dfs(i+1);
    for(int j=0;j<7;j++) grid[cl[j]]=0;
    pn--; nfree+=7;
    if(nodeCount>=nodeLimit) return;
  }
  grid[i]=-1; nfree--;
  dfs(i+1);
  grid[i]=0; nfree++;
}

static void placeAt(int o,int k,int c){
  int x=c%N,y=c/N; int cl[7]; cl[0]=c;
  for(int j=0;j<6;j++) cl[j+1]=(y+offs[o][k][j][1])*N + (x+offs[o][k][j][0]);
  int slot=pn;
  for(int j=0;j<7;j++){ grid[cl[j]]=slot+1; pcell[slot][j]=cl[j]; }
  pn++; nfree-=7;
}

static void undoToBase(void){
  while(pn>basePn){ pn--; for(int j=0;j<7;j++){ grid[pcell[pn][j]]=0; nfree++; } }
}

static int tryPlace(int c){
  int x=c%N,y=c/N;
  int o=rnd(8), k=rnd(7);
  int o0=o,k0=k;
  do{
    int ok=1;
    for(int j=0;j<6;j++){
      int xx=x+offs[o][k][j][0], yy=y+offs[o][k][j][1];
      if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;}
      if(grid[yy*N+xx]!=0){ok=0;break;}
    }
    if(ok){ placeAt(o,k,c); return 1; }
    k++; if(k==7){k=0;o=(o+1)&7;}
  }while(!(o==o0&&k==k0));
  return 0;
}

static void polish(void){
  int changed=1, guard=0;
  while(changed && guard++<6){
    changed=0;
    int start=rnd(NC);
    for(int t=0;t<NC;t++){
      int c=(start+t)%NC;
      if(grid[c]==0){ if(tryPlace(c)){ changed=1; } }
    }
  }
}

int main(int argc,char**argv){
  t0=clock();
  tlimit = argc>1? atof(argv[1]) : 30.0;
  if(argc>2) rngs = strtoull(argv[2],0,10);
  build();
  memset(grid,0,sizeof grid); pn=0; nfree=NC;
  /* initial greedy */
  for(int rep=0;rep<40;rep++){ int start=rnd(NC); for(int t=0;t<NC;t++){int c=(start+t)%NC; if(grid[c]==0) tryPlace(c);} }
  fprintf(stderr,"initial %d\n",pn);
  save("/work/sol_c.txt");
  basePn=pn; bestPn=pn;
  long iter=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    iter++;
    int s = 7 + rnd(9);
    int x0=rnd(N-s+1), y0=rnd(N-s+1);
    int x1=x0+s, y1=y0+s;
    /* remove pieces intersecting rect */
    int saved[200][7]; int nSaved=0;
    int oldTotal=pn;
    for(int y=y0;y<y1;y++) for(int x=x0;x<x1;x++){
      int c=y*N+x;
      if(grid[c]>0){
        int slot=grid[c]-1;
        int id=slot+1;
        /* record */
        if(nSaved<200){ for(int j=0;j<7;j++) saved[nSaved][j]=pcell[slot][j]; nSaved++; }
        /* remove piece: free cells, swap last into slot */
        for(int j=0;j<7;j++){ grid[pcell[slot][j]]=0; nfree++; }
        int last=pn-1;
        if(slot!=last){
          for(int j=0;j<7;j++){ pcell[slot][j]=pcell[last][j]; grid[pcell[slot][j]]=slot+1; }
        }
        pn--;
      }
    }
    basePn=pn; bestPn=pn; bestDepth=0; nodeCount=0;
    nodeLimit = 2000 + rnd(4000);
    dfs(0);
    if(bestPn>basePn){
      undoToBase();
      for(int d=0;d<bestDepth;d++) placeAt(bestChoice[d][0],bestChoice[d][1],bestChoice[d][2]);
    }
    polish();
    if(pn<oldTotal){
      /* reject: restore */
      undoToBase();
      for(int s2=0;s2<nSaved;s2++){ int c=saved[s2][0]; int x=c%N,y=c/N; (void)x;(void)y;
        int slot=pn; for(int j=0;j<7;j++){ grid[saved[s2][j]]=slot+1; pcell[slot][j]=saved[s2][j]; } pn++; nfree-=7; }
      /* note: nfree accounting above is approximate but consistent for placements */
    } else {
      if(pn>gbestScore) save("/work/sol_c.txt");
    }
    if((iter&255)==0){
      fprintf(stderr,"iter %ld t=%.1f pn=%d best=%d\n",iter,(double)(clock()-t0)/CLOCKS_PER_SEC,pn,gbestScore);
    }
  }
  fprintf(stderr,"done pn=%d best=%d iters=%ld\n",pn,gbestScore,iter);
  save("/work/sol_c.txt");
  return 0;
}

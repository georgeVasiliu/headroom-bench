#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int ori[8][7][2]; static int nori;
static int pc[MAXP][7]; static int np;
static int cs[NC+1]; static int *cl;

static int16_t occ[NC];
static int cnt;
static int16_t bestocc[NC]; static int bestcnt=-1;

static unsigned long rs=88172645463325252UL;
static inline unsigned long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static int cmpc(const void*a,const void*b){ const int *x=a,*y=b; if(x[0]!=y[0])return x[0]-y[0]; return x[1]-y[1]; }

static void genori(void){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P,sizeof(P));
  nori=0;
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; if(m) x=-x; t[i][0]=x; t[i][1]=y; }
      int mx=99,my=99; for(int i=0;i<7;i++){ if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1]; }
      for(int i=0;i<7;i++){ t[i][0]-=mx; t[i][1]-=my; }
      qsort(t,7,sizeof(int)*2,cmpc);
      int dup=0;
      for(int k=0;k<nori;k++){ int same=1; for(int i=0;i<7;i++) if(ori[k][i][0]!=t[i][0]||ori[k][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){ ori[nori][i][0]=t[i][0]; ori[nori][i][1]=t[i][1]; } nori++; }
    }
    int t2[7][2]; for(int i=0;i<7;i++){ t2[i][0]=cur[i][1]; t2[i][1]=-cur[i][0]; } memcpy(cur,t2,sizeof(cur));
  }
}

static void genplace(void){
  np=0;
  for(int s=0;s<nori;s++){
    int w=0,h=0; for(int i=0;i<7;i++){ if(ori[s][i][0]>w)w=ori[s][i][0]; if(ori[s][i][1]>h)h=ori[s][i][1]; }
    for(int dy=0;dy+h<N;dy++) for(int dx=0;dx+w<N;dx++){
      for(int i=0;i<7;i++) pc[np][i]=(dy+ori[s][i][1])*N+(dx+ori[s][i][0]);
      np++;
    }
  }
  int *deg=calloc(NC,sizeof(int));
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) deg[pc[p][i]]++;
  cs[0]=0; for(int c=0;c<NC;c++) cs[c+1]=cs[c]+deg[c];
  cl=malloc(sizeof(int)*cs[NC]);
  int *pos=malloc(sizeof(int)*NC); memcpy(pos,cs,sizeof(int)*NC);
  for(int p=0;p<np;p++) for(int i=0;i<7;i++) cl[pos[pc[p][i]]++]=p;
  free(deg);free(pos);
}

static inline int feasible(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) if(occ[c[i]]!=-1) return 0; return 1; }
static inline void place(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) occ[c[i]]=p; cnt++; }
static inline void unplace(int p){ const int*c=pc[p]; for(int i=0;i<7;i++) occ[c[i]]=-1; cnt--; }

static int order[NC];

static void greedy_from_scratch(void){
  memset(occ,0xff,sizeof(occ)); cnt=0;
  for(int i=0;i<NC;i++) order[i]=i;
  for(int i=NC-1;i>0;i--){ int j=rndi(i+1); int t=order[i];order[i]=order[j];order[j]=t; }
  for(int k=0;k<NC;k++){
    int c=order[k]; if(occ[c]!=-1) continue;
    int nf=0, chosen=-1;
    for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(rndi(nf)==0) chosen=p; } }
    if(chosen>=0) place(chosen);
  }
}

static void save_best(void){ bestcnt=cnt; memcpy(bestocc,occ,sizeof(occ)); }

static void write_sol(const char*path){
  FILE*f=fopen(path,"w"); int tot=0;
  for(int p=0;p<np;p++){
    int present=1; for(int i=0;i<7;i++) if(bestocc[pc[p][i]]!=p){present=0;break;}
    if(!present) continue;
    for(int i=0;i<7;i++){ int c=pc[p][i]; fprintf(f,"%d %d%c",c%N,c/N, i==6?'\n':' '); }
    tot++;
  }
  fclose(f);
  fprintf(stderr,"wrote %d pieces to %s\n",tot,path);
}

#define MAXF 2048
static int removed[MAXF]; static int nrem;
static int freedc[MAXF]; static int nfreed;
static int deadc[256]; static int ndeadc;

static void recreate_random(void){
  for(int i=nfreed-1;i>0;i--){ int j=rndi(i+1); int t=freedc[i];freedc[i]=freedc[j];freedc[j]=t; }
  for(int k=0;k<nfreed;k++){
    int c=freedc[k]; if(occ[c]!=-1) continue;
    int nf=0, chosen=-1;
    for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(rndi(nf)==0) chosen=p; } }
    if(chosen>=0) place(chosen);
  }
}

/* min-options greedy fill */
static void recreate_min(void){
  ndeadc=0;
  while(1){
    int bestc=-1,bestn=1000;
    for(int k=0;k<nfreed;k++){
      int c=freedc[k]; if(occ[c]!=-1) continue;
      int nf=0;
      for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(nf>=bestn) break; } }
      if(nf<bestn){ bestn=nf; bestc=c; if(nf==0) break; }
    }
    if(bestc<0) break;
    if(bestn==0){ occ[bestc]=-2; deadc[ndeadc++]=bestc; continue; }
    int nf=0,chosen=-1;
    for(int idx=cs[bestc];idx<cs[bestc+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(rndi(nf)==0) chosen=p; } }
    place(chosen);
  }
  for(int k=0;k<ndeadc;k++) occ[deadc[k]]=-1;
  ndeadc=0;
}

/* DFS fill */
static int nodeleft, localbest, ndead;
static int deadmark[512];
static int pathp[400], npath;
static int bestpath[400], nbestpath;
static void dfs(void){
  if(nodeleft<=0) return;
  nodeleft--;
  int bestc=-1,bestn=1000;
  for(int k=0;k<nfreed;k++){
    int c=freedc[k]; if(occ[c]!=-1) continue;
    int nf=0;
    for(int idx=cs[c];idx<cs[c+1];idx++){ int p=cl[idx]; if(feasible(p)){ nf++; if(nf>=bestn) break; } }
    if(nf<bestn){ bestn=nf; bestc=c; if(nf==0) break; }
  }
  if(bestc<0){
    if(cnt>localbest){ localbest=cnt; nbestpath=npath; memcpy(bestpath,pathp,sizeof(int)*npath); }
    return;
  }
  if(bestn==0){
    occ[bestc]=-2; deadmark[ndead++]=bestc;
    dfs();
    ndead--; occ[bestc]=-1;
    return;
  }
  int plist[64],npl=0;
  for(int idx=cs[bestc];idx<cs[bestc+1];idx++){ int p=cl[idx]; if(feasible(p)) plist[npl++]=p; }
  for(int i=npl-1;i>0;i--){int j=rndi(i+1);int t=plist[i];plist[i]=plist[j];plist[j]=t;}
  for(int i=0;i<npl;i++){
    if(nodeleft<=0) break;
    place(plist[i]); pathp[npath++]=plist[i];
    dfs();
    npath--; unplace(plist[i]);
  }
}

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):60.0;
  unsigned long seed = argc>2?strtoul(argv[2],0,10):12345;
  int cfg = argc>3?atoi(argv[3]):0;
  rs = seed*2654435761UL + 88172645463325252UL; if(!rs) rs=1;
  genori(); genplace();
  fprintf(stderr,"nori=%d np=%d\n",nori,np);
  clock_t t0=clock();
  for(int r=0;r<30;r++){ greedy_from_scratch(); if(cnt>bestcnt) save_best(); }
  fprintf(stderr,"init best=%d\n",bestcnt);
  long iter=0, since=0;
  int seen[2048];
  while(1){
    iter++; since++;
    if((iter&63)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    int mode;
    int rr=rndi(100);
    if(rr<45) mode=0; else if(rr<70) mode=1; else if(rr<85) mode=2; else mode=3;
    int r;
    if(mode==3) r=0; else if(mode==2) r=2+rndi(2); else if(mode==1) r=2+rndi(3); else r=2+rndi(5);
    int cx,cy;
    if(rndi(100)<60){
      int tries=0,found=-1;
      while(tries<30){ int c=rndi(NC); if(occ[c]==-1){found=c;break;} tries++; }
      if(found>=0){ cx=found%N; cy=found/N; }
      else { cx=rndi(N); cy=rndi(N); }
    } else { cx=rndi(N); cy=rndi(N); }
    int x0,x1,y0,y1;
    if(mode==3){ int hh=4+rndi(5); int yy=rndi(N-hh+1); y0=yy; y1=yy+hh-1; x0=0; x1=N-1; }
    else { x0=cx-r<0?0:cx-r; x1=cx+r>=N?N-1:cx+r; y0=cy-r<0?0:cy-r; y1=cy+r>=N?N-1:cy+r; }
    nrem=0; nfreed=0;
    int nseen=0;
    for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){
      int c=y*N+x; int p=occ[c];
      if(p<0) continue;
      int dup=0; for(int i=0;i<nseen;i++) if(seen[i]==p){dup=1;break;}
      if(dup) continue;
      seen[nseen++]=p;
    }
    if(nseen==0) continue;
    for(int i=0;i<nseen;i++){ int p=seen[i]; unplace(p); removed[nrem++]=p; for(int j=0;j<7;j++) freedc[nfreed++]=pc[p][j]; }
    int oldtotal=cnt+nrem;
    npath=0;
    if(mode==0) recreate_random();
    else if(mode==1) recreate_min();
    else if(mode==3) {
      nodeleft = 1500 + rndi(2500);
      localbest=-1; ndead=0; nbestpath=0;
      dfs();
      for(int k=0;k<ndead;k++) occ[deadmark[k]]=-1;
      ndead=0;
      for(int i=0;i<nbestpath;i++) place(bestpath[i]);
    }
    else {
      nodeleft = 150 + rndi(350);
      localbest=-1; ndead=0; nbestpath=0;
      dfs();
      for(int k=0;k<ndead;k++) occ[deadmark[k]]=-1;
      ndead=0;
      for(int i=0;i<nbestpath;i++) place(bestpath[i]);
    }
    if(cnt>bestcnt){ save_best(); since=0; }
    if(cnt<oldtotal){
      for(int k=0;k<nfreed;k++){ int c=freedc[k]; int p=occ[c]; if(p>=0) unplace(p); }
      for(int i=0;i<nrem;i++) place(removed[i]);
    }
    if(cfg==1 && since>400000){ /* diversify: restart from best */
      memcpy(occ,bestocc,sizeof(occ)); cnt=bestcnt; since=0;
    }
  }
  fprintf(stderr,"iters=%ld best=%d\n",iter,bestcnt);
  write_sol("/work/best.txt");
  return 0;
}

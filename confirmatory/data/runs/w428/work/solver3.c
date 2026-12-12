#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define W ((NC+63)/64)

static int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
static int nplace;
static uint64_t *masks;
static int *cstart, *clist, *cclen;
static uint64_t cov[W];
static int *placedP; static int nplaced;
static int bestCount=0; static int *bestP; static int bestN=0;
static uint64_t g_seed=88172645463325252ULL;
static inline uint64_t xr(void){ g_seed^=g_seed<<13; g_seed^=g_seed>>7; g_seed^=g_seed<<17; return g_seed; }
static inline int rnd(int n){ return (int)(xr()%(uint64_t)n); }

static inline int getcov(int c){return (int)((cov[c>>6]>>(c&63))&1ULL);}
static int feasible(int p){
  const uint64_t *m=&masks[(size_t)p*W];
  for(int w=0;w<W;w++) if(m[w]&cov[w]) return 0;
  return 1;
}
static int shapes[8][7][2]; static int nsh=0;
static void addshape(int cells[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=cells[i][0]-mx;t[i][1]=cells[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
      int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  for(int s=0;s<nsh;s++){int same=1;
    for(int i=0;i<7;i++) if(shapes[s][i][0]!=t[i][0]||shapes[s][i][1]!=t[i][1]){same=0;break;}
    if(same) return;}
  for(int i=0;i<7;i++){shapes[nsh][i][0]=t[i][0];shapes[nsh][i][1]=t[i][1];}
  nsh++;
}
static void genShapes(void){
  int base[7][2]; for(int i=0;i<7;i++){base[i][0]=PX[i];base[i][1]=PY[i];}
  for(int flip=0;flip<2;flip++) for(int r=0;r<4;r++){
      int cur[7][2];
      for(int i=0;i<7;i++){ int x=base[i][0], y=base[i][1];
        if(flip) x=-x;
        for(int k=0;k<r;k++){ int nx=y, ny=-x; x=nx; y=ny; }
        cur[i][0]=x; cur[i][1]=y; }
      addshape(cur);
  }
}
static void genPlacements(void){
  int cap=0;
  for(int s=0;s<nsh;s++){int mx=0,my=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
    cap += (N-mx)*(N-my);}
  masks = malloc((size_t)cap*W*sizeof(uint64_t));
  int n=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
    for(int tx=0;tx+mx<N;tx++) for(int ty=0;ty+my<N;ty++){
      uint64_t *m=&masks[(size_t)n*W]; memset(m,0,W*sizeof(uint64_t));
      for(int i=0;i<7;i++){ int c=(tx+shapes[s][i][0])*N+(ty+shapes[s][i][1]); m[c>>6]|=1ULL<<(c&63); }
      n++;
    }
  }
  nplace=n;
  cclen=calloc(NC,sizeof(int)); cstart=malloc(NC*sizeof(int));
  for(int p=0;p<nplace;p++){ const uint64_t *m=&masks[(size_t)p*W];
    for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; cclen[w*64+b]++; } } }
  int tot=0; for(int c=0;c<NC;c++){ cstart[c]=tot; tot+=cclen[c]; }
  clist=malloc((size_t)tot*sizeof(int));
  int *fillp=calloc(NC,sizeof(int));
  for(int p=0;p<nplace;p++){ const uint64_t *m=&masks[(size_t)p*W];
    for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int c=w*64+b; clist[cstart[c]+fillp[c]++]=p; } } }
  free(fillp);
}
static int act[NC];
/* greedy randomized MRV fill on given target cells (only cells not already covered) */
static void greedy(int *targ,int nt){
  int na=0;
  for(int i=0;i<nt;i++) if(!getcov(targ[i])) act[na++]=targ[i];
  while(na>0){
    int bi=-1,bcnt=1<<30;
    int start=rnd(na);
    for(int t=0;t<na;t++){
      int i=(start+t)%na; int c=act[i]; int cnt=0;
      int st=cstart[c], en=st+cclen[c];
      for(int j=st;j<en;j++){ if(feasible(clist[j])) cnt++; if(cnt>=bcnt) break; }
      if(cnt<bcnt){bcnt=cnt;bi=i; if(cnt==0) break;}
    }
    if(bcnt==0){ act[bi]=act[--na]; continue; }
    int c=act[bi];
    int st=cstart[c], en=st+cclen[c];
    int cand[600]; int nc=0;
    for(int j=st;j<en;j++){ int p=clist[j]; if(feasible(p)){ if(nc<600) cand[nc++]=p; } }
    int p=cand[rnd(nc)];
    const uint64_t *m=&masks[(size_t)p*W];
    for(int w=0;w<W;w++) cov[w]|=m[w];
    placedP[nplaced++]=p;
    int k=0;
    for(int i=0;i<na;i++){ if(!getcov(act[i])) act[k++]=act[i]; }
    na=k;
  }
}
static void rebuildCov(void){
  memset(cov,0,W*sizeof(uint64_t));
  for(int i=0;i<nplaced;i++){ const uint64_t *m=&masks[(size_t)placedP[i]*W]; for(int w=0;w<W;w++) cov[w]|=m[w]; }
}
static void writeBest(const char *fn){
  FILE *f=fopen(fn,"w");
  for(int i=0;i<bestN;i++){
    const uint64_t *m=&masks[(size_t)bestP[i]*W];
    int first=1;
    for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int c=w*64+b;
      if(!first) fprintf(f," "); first=0; fprintf(f,"%d %d",c/N,c%N); } }
    fprintf(f,"\n");
  }
  fclose(f);
}
static int *targ;
static uint64_t savedCov[W]; static int *savedP;
static uint64_t bestCov[W]; static int *bestP2; static int bestN2;

static int outpathGiven=0; static char outpath[512];
static int *hhead; static int *hnext;
static void buildHash(void){
  int HS=1<<16; hhead=malloc(HS*sizeof(int)); hnext=malloc(nplace*sizeof(int));
  for(int i=0;i<HS;i++)hhead[i]=-1;
  for(int p=0;p<nplace;p++){ unsigned h=(unsigned)(masks[(size_t)p*W]*2654435761u)&(HS-1); hnext[p]=hhead[h]; hhead[h]=p; }
}
static int findPlacement(uint64_t *m){
  int HS=1<<16; unsigned h=(unsigned)(m[0]*2654435761u)&(HS-1);
  for(int p=hhead[h];p>=0;p=hnext[p]){ if(memcmp(&masks[(size_t)p*W],m,W*sizeof(uint64_t))==0) return p; }
  return -1;
}
static int loadInit(const char *fn){
  FILE *f=fopen(fn,"r"); if(!f) return 0;
  char line[4096]; int cnt=0; uint64_t m[W];
  while(fgets(line,sizeof(line),f)){
    memset(m,0,W*sizeof(uint64_t));
    int vals[14], nv=0; char *p=line;
    while(nv<14){ while(*p&&(*p<'0'||*p>'9'))p++; if(!*p)break; vals[nv++]=atoi(p); while(*p>='0'&&*p<='9')p++; }
    if(nv!=14) continue;
    for(int i=0;i<7;i++){ int c=vals[2*i]*N+vals[2*i+1]; m[c>>6]|=1ULL<<(c&63); }
    int pp=findPlacement(m); if(pp<0) continue;
    placedP[nplaced++]=pp; cnt++;
  }
  fclose(f); rebuildCov(); return cnt;
}
int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  g_seed = argc>2? (uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345 : 12345;
  if(g_seed==0) g_seed=1;
  clock_t t0=clock();
  if(argc>3){ strncpy(outpath,argv[3],500); outpathGiven=1; }
  genShapes(); genPlacements(); buildHash();
  placedP=malloc(1000*sizeof(int)); bestP=malloc(1000*sizeof(int));
  savedP=malloc(1000*sizeof(int)); bestP2=malloc(1000*sizeof(int));
  targ=malloc(NC*sizeof(int));
  int *allcells=malloc(NC*sizeof(int));
  for(int c=0;c<NC;c++) allcells[c]=c;
  /* initial: best of several greedy fills */
  int initBest=-1;
  for(int r=0;r<30;r++){
    for(int i=NC-1;i>0;i--){ int j=rnd(i+1); int t=allcells[i];allcells[i]=allcells[j];allcells[j]=t; }
    nplaced=0; memset(cov,0,W*sizeof(uint64_t));
    greedy(allcells,NC);
    if(nplaced>initBest){ initBest=nplaced; memcpy(bestP,placedP,nplaced*sizeof(int)); }
  }
  nplaced=initBest; memcpy(placedP,bestP,nplaced*sizeof(int)); rebuildCov();
  if(argc>4){ nplaced=0; memset(cov,0,W*sizeof(uint64_t)); int l=loadInit(argv[4]); if(l>initBest){ fprintf(stderr,"warm start %d\n",l); } }
  bestCount=nplaced; bestN=nplaced; memcpy(bestP,placedP,nplaced*sizeof(int)); writeBest(outpathGiven?outpath:"/work/best.txt");
  fprintf(stderr,"init %d\n",bestCount);

  long iters=0, sinceImp=2000;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    iters++; sinceImp++;
    int saveN=nplaced;
    memcpy(savedP,placedP,nplaced*sizeof(int));
    memcpy(savedCov,cov,W*sizeof(uint64_t));
    int nt=0;
    int mode=rnd(10);
    int x0,y0,x1,y1;
    if(mode<2 && sinceImp>2000){
      /* big ruin: random 45% of pieces */
      char *rem=calloc(nplaced,1);
      int kk=nplaced*45/100;
      for(int j=0;j<kk;j++){ int i=rnd(nplaced); if(rem[i]) j--; else rem[i]=1; }
      int k=0;
      for(int i=0;i<nplaced;i++){ const uint64_t *m=&masks[(size_t)placedP[i]*W];
        if(rem[i]){ for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){int b=__builtin_ctzll(x);x&=x-1;targ[nt++]=w*64+b;} } }
        else placedP[k++]=placedP[i]; }
      nplaced=k; free(rem); sinceImp=0;
    } else if(mode<7){
      /* window around random uncovered cell (or random) */
      int s=6+rnd(13);
      if(sinceImp>300) s=10+rnd(14);
      int cx,cy;
      if(mode<5){ /* around an uncovered cell */
        int tries=0, found=0;
        while(tries<200){ int c=rnd(NC); if(!getcov(c)){cx=c/N;cy=c%N;found=1;break;} tries++; }
        if(!found){cx=rnd(N);cy=rnd(N);}
      } else { cx=rnd(N); cy=rnd(N); }
      x0=cx-s/2; y0=cy-s/2; x1=x0+s; y1=y0+s;
      int k=0;
      for(int i=0;i<nplaced;i++){
        const uint64_t *m=&masks[(size_t)placedP[i]*W];
        int hit=0;
        for(int w=0;w<W&&!hit;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int c=w*64+b;
          int px=c/N, py=c%N; if(px>=x0&&px<x1&&py>=y0&&py<y1){hit=1;break;} } }
        if(hit){ for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){int b=__builtin_ctzll(x);x&=x-1;targ[nt++]=w*64+b;} } }
        else placedP[k++]=placedP[i];
      }
      nplaced=k;
    } else {
      int kk=4+rnd(20); if(kk>nplaced) kk=nplaced;
      char *rem=calloc(nplaced,1);
      for(int j=0;j<kk;j++){ int i=rnd(nplaced); if(rem[i]) j--; else rem[i]=1; }
      int k=0;
      for(int i=0;i<nplaced;i++){ const uint64_t *m=&masks[(size_t)placedP[i]*W];
        if(rem[i]){ for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){int b=__builtin_ctzll(x);x&=x-1;targ[nt++]=w*64+b;} } }
        else placedP[k++]=placedP[i]; }
      nplaced=k; free(rem);
    }
    rebuildCov();
    /* save post-removal base state, then multi-restart greedy */
    static uint64_t baseCov[W]; memcpy(baseCov,cov,W*sizeof(uint64_t));
    static int baseP[1000]; memcpy(baseP,placedP,nplaced*sizeof(int));
    int baseN=nplaced;
    int bestN2=baseN; static uint64_t bestCov[W]; memcpy(bestCov,cov,W*sizeof(uint64_t));
    static int bestP2[1000]; memcpy(bestP2,placedP,nplaced*sizeof(int));
    int nr = 4;
    for(int r=0;r<nr;r++){
      if(r>0){ memcpy(cov,baseCov,W*sizeof(uint64_t)); nplaced=baseN; memcpy(placedP,baseP,baseN*sizeof(int)); }
      greedy(targ,nt);
      if(nplaced>bestN2){ bestN2=nplaced; memcpy(bestCov,cov,W*sizeof(uint64_t)); memcpy(bestP2,placedP,nplaced*sizeof(int)); }
    }
    nplaced=bestN2; memcpy(placedP,bestP2,nplaced*sizeof(int)); memcpy(cov,bestCov,W*sizeof(uint64_t));
    if(nplaced>bestCount){ bestCount=nplaced; bestN=nplaced; memcpy(bestP,placedP,nplaced*sizeof(int)); writeBest(outpathGiven?outpath:"/work/best.txt"); sinceImp=0;
      fprintf(stderr,"it %ld best %d t=%.1f\n",iters,bestCount,(double)(clock()-t0)/CLOCKS_PER_SEC); }
    if(nplaced<saveN){ nplaced=saveN; memcpy(placedP,savedP,nplaced*sizeof(int)); memcpy(cov,savedCov,W*sizeof(uint64_t)); }
  }
  fprintf(stderr,"iters %ld best %d\n",iters,bestCount);
  writeBest(outpathGiven?outpath:"/work/best.txt");
  return 0;
}

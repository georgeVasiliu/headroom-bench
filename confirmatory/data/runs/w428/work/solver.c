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

static inline int cellid(int x,int y){return x*N+y;}
static inline int getcov(int c){return (int)((cov[c>>6]>>(c&63))&1ULL);}
static inline void setcov(int c){cov[c>>6]|=1ULL<<(c&63);}

static int feasible(int p){
  const uint64_t *m=&masks[(size_t)p*W];
  for(int w=0;w<W;w++) if(m[w]&cov[w]) return 0;
  return 1;
}

/* ---------- placement generation ---------- */
static int shapes[8][7][2]; static int nsh=0;

static void addshape(int cells[7][2]){
  int mx=1000,my=1000;
  for(int i=0;i<7;i++){ if(cells[i][0]<mx)mx=cells[i][0]; if(cells[i][1]<my)my=cells[i][1]; }
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=cells[i][0]-mx;t[i][1]=cells[i][1]-my;}
  /* sort for canonical compare */
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
    if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){
      int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
  for(int s=0;s<nsh;s++){
    int same=1;
    for(int i=0;i<7;i++) if(shapes[s][i][0]!=t[i][0]||shapes[s][i][1]!=t[i][1]){same=0;break;}
    if(same) return;
  }
  for(int i=0;i<7;i++){shapes[nsh][i][0]=t[i][0];shapes[nsh][i][1]=t[i][1];}
  nsh++;
}

static void genShapes(void){
  int base[7][2]; for(int i=0;i<7;i++){base[i][0]=PX[i];base[i][1]=PY[i];}
  for(int flip=0;flip<2;flip++){
    for(int r=0;r<4;r++){
      int cur[7][2];
      for(int i=0;i<7;i++){
        int x=base[i][0], y=base[i][1];
        if(flip) x=-x;
        for(int k=0;k<r;k++){ int nx=y, ny=-x; x=nx; y=ny; }
        cur[i][0]=x; cur[i][1]=y;
      }
      addshape(cur);
    }
  }
}

static void genPlacements(void){
  /* count */
  int cap=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
    cap += (N-mx)*(N-my);
  }
  masks = malloc((size_t)cap*W*sizeof(uint64_t));
  int n=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;
    for(int i=0;i<7;i++){ if(shapes[s][i][0]>mx)mx=shapes[s][i][0]; if(shapes[s][i][1]>my)my=shapes[s][i][1]; }
    for(int tx=0;tx+mx<N;tx++) for(int ty=0;ty+my<N;ty++){
      uint64_t *m=&masks[(size_t)n*W];
      memset(m,0,W*sizeof(uint64_t));
      for(int i=0;i<7;i++){
        int c=cellid(tx+shapes[s][i][0], ty+shapes[s][i][1]);
        m[c>>6]|=1ULL<<(c&63);
      }
      n++;
    }
  }
  nplace=n;
  /* cell -> placements */
  cclen=calloc(NC,sizeof(int));
  cstart=malloc(NC*sizeof(int));
  for(int p=0;p<nplace;p++){
    const uint64_t *m=&masks[(size_t)p*W];
    for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; cclen[w*64+b]++; } }
  }
  int tot=0; for(int c=0;c<NC;c++){ cstart[c]=tot; tot+=cclen[c]; }
  clist=malloc((size_t)tot*sizeof(int));
  int *fill=calloc(NC,sizeof(int));
  for(int p=0;p<nplace;p++){
    const uint64_t *m=&masks[(size_t)p*W];
    for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int c=w*64+b; clist[cstart[c]+fill[c]++]=p; } }
  }
  free(fill);
}

/* ---------- fill ---------- */
static int act[NC];
static int rnd(void){ return (int)((unsigned)rand()&0x7fffffff); }

static int fill(int *targ,int nt){
  int na=0;
  for(int i=0;i<nt;i++) if(!getcov(targ[i])) act[na++]=targ[i];
  int nnew=0;
  while(na>0){
    int bi=-1,bcnt=1<<30,bcell=-1;
    for(int i=0;i<na;i++){
      int c=act[i]; int cnt=0;
      int st=cstart[c], en=st+cclen[c];
      for(int j=st;j<en;j++){ if(feasible(clist[j])) cnt++; }
      if(cnt<bcnt){bcnt=cnt;bi=i;bcell=c; if(cnt==0) break;}
    }
    if(bcnt==0){ act[bi]=act[--na]; continue; }
    /* pick random feasible */
    int st=cstart[bcell], en=st+cclen[bcell];
    int cand[512]; int nc=0;
    for(int j=st;j<en;j++){ int p=clist[j]; if(feasible(p)){ if(nc<512) cand[nc++]=p; } }
    int p=cand[rnd()%nc];
    const uint64_t *m=&masks[(size_t)p*W];
    for(int w=0;w<W;w++) cov[w]|=m[w];
    placedP[nplaced++]=p; nnew++;
    /* compact */
    int k=0;
    for(int i=0;i<na;i++){ if(!getcov(act[i])) act[k++]=act[i]; }
    na=k;
  }
  return nnew;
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

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  unsigned seed = argc>2? (unsigned)atoi(argv[2]) : 12345;
  srand(seed);
  clock_t t0=clock();
  genShapes();
  fprintf(stderr,"shapes %d\n",nsh);
  genPlacements();
  fprintf(stderr,"placements %d\n",nplace);
  placedP=malloc(500*sizeof(int));
  bestP=malloc(500*sizeof(int));
  int *savedP=malloc(500*sizeof(int));
  uint64_t savedCov[W];

  int *allcells=malloc(NC*sizeof(int));
  for(int c=0;c<NC;c++) allcells[c]=c;
  /* random shuffle */
  for(int i=NC-1;i>0;i--){ int j=rnd()%(i+1); int t=allcells[i];allcells[i]=allcells[j];allcells[j]=t; }
  nplaced=0; memset(cov,0,W*sizeof(uint64_t));
  fill(allcells,NC);
  fprintf(stderr,"greedy %d\n",nplaced);
  if(nplaced>bestCount){bestCount=nplaced;bestN=nplaced;memcpy(bestP,placedP,nplaced*sizeof(int));writeBest("/work/best.txt");}

  int *targ=malloc(NC*sizeof(int));
  long iters=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
    iters++;
    int saveN=nplaced;
    memcpy(savedP,placedP,nplaced*sizeof(int));
    memcpy(savedCov,cov,W*sizeof(uint64_t));
    /* choose window */
    int mode=rnd()%3;
    int nt=0;
    if(mode==0){
      int s=4+rnd()%14;
      int x0=rnd()%N, y0=rnd()%N;
      int x1=x0+s, y1=y0+s; if(x1>N)x1=N; if(y1>N)y1=N;
      int k=0;
      for(int i=0;i<nplaced;i++){
        const uint64_t *m=&masks[(size_t)placedP[i]*W];
        int hit=0;
        for(int w=0;w<W&&!hit;w++){ uint64_t x=m[w]; while(x){ int b=__builtin_ctzll(x); x&=x-1; int c=w*64+b;
          int cx=c/N, cy=c%N; if(cx>=x0&&cx<x1&&cy>=y0&&cy<y1){hit=1;break;} } }
        if(hit){ for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){int b=__builtin_ctzll(x);x&=x-1;targ[nt++]=w*64+b;} } }
        else placedP[k++]=placedP[i];
      }
      nplaced=k;
    } else {
      int kk = (mode==1)? (5+rnd()%25) : (20+rnd()%80);
      if(kk>nplaced) kk=nplaced;
      char *rem=calloc(nplaced,1);
      for(int j=0;j<kk;j++){ int i=rnd()%nplaced; if(rem[i]) j--; else rem[i]=1; }
      int k=0;
      for(int i=0;i<nplaced;i++){
        const uint64_t *m=&masks[(size_t)placedP[i]*W];
        if(rem[i]){ for(int w=0;w<W;w++){ uint64_t x=m[w]; while(x){int b=__builtin_ctzll(x);x&=x-1;targ[nt++]=w*64+b;} } }
        else placedP[k++]=placedP[i];
      }
      nplaced=k; free(rem);
    }
    rebuildCov();
    fill(targ,nt);
    if(nplaced>bestCount){ bestCount=nplaced; bestN=nplaced; memcpy(bestP,placedP,nplaced*sizeof(int)); writeBest("/work/best.txt");
      fprintf(stderr,"iter %ld best %d t=%.1f\n",iters,bestCount,(double)(clock()-t0)/CLOCKS_PER_SEC); }
    if(nplaced<saveN){ if(!(nplaced==saveN-1 && (rnd()%20)==0)){ nplaced=saveN; memcpy(placedP,savedP,nplaced*sizeof(int)); memcpy(cov,savedCov,W*sizeof(uint64_t)); } }
  }
  fprintf(stderr,"iters %ld best %d\n",iters,bestCount);
  writeBest("/work/best.txt");
  return 0;
}

// LNS packer: window-exact re-tiling, monotone improvement, saves best to disk.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7
#define MAXSLOT 400

static int base[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int (*pl)[PS];
static int npl=0;
static int *cellStart, *plIdx;

static int grid[NC];           // 0 empty, slot+1
static int slotPl[MAXSLOT], slotAlive[MAXSLOT];
static int nslots=0;

static int bestPieces=0;
static int t0;
static int timeLimit;

static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}

static void buildPlacements(void){
  int shapes[8][PS]; int ns=0;
  int cur[PS][2], tmp[PS][2];
  for(int i=0;i<PS;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<PS;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int m=0;m<2;m++){
      int s[PS][2];
      for(int i=0;i<PS;i++){s[i][0]=m?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}
      int mnx=99,mny=99;
      for(int i=0;i<PS;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
      int cc[PS];
      for(int i=0;i<PS;i++) cc[i]=(s[i][1]-mny)*N+(s[i][0]-mnx);
      qsort(cc,PS,sizeof(int),cmpint);
      int dup=0; for(int k=0;k<ns;k++) if(!memcmp(shapes[k],cc,sizeof(cc))){dup=1;break;}
      if(!dup){memcpy(shapes[ns],cc,sizeof(cc));ns++;}
    }
  }
  pl = malloc(sizeof(int)*PS*NC*8);
  int cap=NC*8;
  cellStart=calloc(NC+1,sizeof(int));
  int *cnt=calloc(NC,sizeof(int));
  for(int s=0;s<ns;s++){
    int mx=0,my=0;
    for(int i=0;i<PS;i++){int x=shapes[s][i]%N,y=shapes[s][i]/N;if(x>mx)mx=x;if(y>my)my=y;}
    for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
      int cells[PS];
      for(int i=0;i<PS;i++){int x=shapes[s][i]%N+ox,y=shapes[s][i]/N+oy;cells[i]=y*N+x;}
      if(npl>=cap){fprintf(stderr,"overflow\n");exit(1);}
      qsort(cells,PS,sizeof(int),cmpint);
      memcpy(pl[npl],cells,sizeof(cells));
      for(int i=0;i<PS;i++) cnt[cells[i]]++;
      npl++;
    }
  }
  for(int c=0;c<NC;c++) cellStart[c+1]=cellStart[c]+cnt[c];
  plIdx=malloc(sizeof(int)*cellStart[NC]);
  int *pos=malloc(sizeof(int)*NC); memcpy(pos,cellStart,sizeof(int)*NC);
  for(int p=0;p<npl;p++) for(int i=0;i<PS;i++) plIdx[pos[pl[p][i]]++]=p;
  free(pos);free(cnt);
  fprintf(stderr,"orientations %d placements %d\n",ns,npl);
}

static void writeSol(const char*path){
  FILE*f=fopen(path,"w");
  int cnt=0;
  for(int s=0;s<nslots;s++) if(slotAlive[s]){
    int p=slotPl[s];
    for(int k=0;k<PS;k++){int c=pl[p][k];fprintf(f,"%d %d ",c%N,c/N);}
    fprintf(f,"\n"); cnt++;
  }
  fclose(f);
  fprintf(stderr,"wrote %s with %d pieces\n",path,cnt);
}

static int countPieces(void){int c=0;for(int s=0;s<nslots;s++)if(slotAlive[s])c++;return c;}

static int freeSlots[MAXSLOT]; static int nfree=0;
static int addPiece(int p){
  for(int k=0;k<PS;k++) if(grid[pl[p][k]]) return -1;
  int s;
  if(nfree>0) s=freeSlots[--nfree];
  else { s=nslots++; if(s>=MAXSLOT){fprintf(stderr,"slot overflow\n");exit(1);} }
  slotPl[s]=p; slotAlive[s]=1;
  for(int k=0;k<PS;k++) grid[pl[p][k]]=s+1;
  return s;
}
static void delPiece(int s){
  int p=slotPl[s];
  for(int k=0;k<PS;k++) grid[pl[p][k]]=0;
  slotAlive[s]=0; freeSlots[nfree++]=s;
}

// ---------- window exact solver ----------
static int wmap[NC];         // -1 not in region, else local idx
static int wcell[1024];       // local -> global cell
static int wn=0;
static signed char wcov[1024];
static int wfree;
static int curChosen[64], ncur, bestChosen[64], nbest;
static long long wnodes, wnodeLimit;
static int wrand;
static int keptPlids[MAXSLOT]; static int nkept=0;
static int addedSlots[128]; static int nadded=0;

static int regionPlaceOK(int p){
  for(int k=0;k<PS;k++){int c=pl[p][k];int li=wmap[c];if(li<0||wcov[li])return 0;}
  return 1;
}
static void wdfs(void){
  if(++wnodes>wnodeLimit) return;
  int i=0; while(i<wn && wcov[i]) i++;
  if(i==wn){ if(ncur>nbest){nbest=ncur;memcpy(bestChosen,curChosen,sizeof(int)*ncur);} return; }
  if(ncur + wfree/PS <= nbest) return;   // bound
  int g=wcell[i];
  // gather placements covering g that fit
  int s0=cellStart[g],s1=cellStart[g+1];
  int n=s1-s0; int ord[64];
  for(int k=0;k<n;k++) ord[k]=plIdx[s0+k];
  if(wrand) for(int k=n-1;k>0;k--){int j=rand()%(k+1);int t=ord[k];ord[k]=ord[j];ord[j]=t;}
  for(int k=0;k<n;k++){
    int p=ord[k];
    if(!regionPlaceOK(p)) continue;
    for(int q=0;q<PS;q++) wcov[wmap[pl[p][q]]]=1;
    wfree-=PS;
    curChosen[ncur++]=p;
    wdfs();
    ncur--; wfree+=PS;
    for(int q=0;q<PS;q++) wcov[wmap[pl[p][q]]]=0;
    if(wnodes>wnodeLimit) return;
  }
  // leave cell i empty
  wcov[i]=1; wfree--;
  wdfs();
  wfree++; wcov[i]=0;
}

// try to re-tile window region; returns number of pieces placed
static int solveWindow(int gx0,int gy0,int gx1,int gy1,int nodeLimit,int rnd){
  // collect pieces intersecting window
  static int slotMark[MAXSLOT]; static int stamp=0; stamp++;
  int slist[MAXSLOT]; int nslot=0;
  for(int y=gy0;y<=gy1;y++) for(int x=gx0;x<=gx1;x++){
    int c=y*N+x; int s=grid[c];
    if(s && slotMark[s-1]!=stamp){slotMark[s-1]=stamp;slist[nslot++]=s-1;}
  }
  static int keep[MAXSLOT][PS];
  nkept=0;
  for(int i=0;i<nslot;i++){ int p=slotPl[slist[i]]; keptPlids[nkept++]=p; for(int k=0;k<PS;k++) keep[i][k]=pl[p][k]; }
  for(int i=0;i<nslot;i++) delPiece(slist[i]);
  // region = empty cells in window  UNION  all cells freed by removed pieces
  for(int i=0;i<NC;i++) wmap[i]=-1;
  wn=0;
  for(int y=gy0;y<=gy1;y++) for(int x=gx0;x<=gx1;x++){
    int c=y*N+x;
    if(!grid[c] && wmap[c]<0){ wmap[c]=wn; wcell[wn]=c; wn++; }
  }
  for(int i=0;i<nslot;i++) for(int k=0;k<PS;k++){
    int c=keep[i][k];
    if(wmap[c]<0){ wmap[c]=wn; wcell[wn]=c; wn++; }
  }
  wfree=wn;
  memset(wcov,0,wn);
  ncur=0;nbest=0;wnodes=0;wnodeLimit=nodeLimit;wrand=rnd;
  if(wn>1024){fprintf(stderr,"window too big\n");exit(1);}
  wdfs();
  nadded=0;
  for(int i=0;i<nbest;i++){ int sl=addPiece(bestChosen[i]); if(sl>=0) addedSlots[nadded++]=sl; }
  return nadded;
}

int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  timeLimit=argc>2?atoi(argv[2]):60;
  int rad=argc>3?atoi(argv[3]):6;
  int nodeLimit=argc>4?atoi(argv[4]):300000;
  srand(seed);
  t0=time(NULL);
  buildPlacements();
  memset(grid,0,NC);
  // greedy initial: row-major first empty cell, random valid placement
  for(int c=0;c<NC;c++){
    if(grid[c]) continue;
    int s0=cellStart[c],s1=cellStart[c+1];
    int n=s1-s0; if(n<1) continue;
    int start=rand()%n;
    for(int k=0;k<n;k++){
      int p=plIdx[s0+(start+k)%n];
      if(addPiece(p)>=0) break;
    }
  }
  bestPieces=countPieces();
  fprintf(stderr,"greedy pieces %d\n",bestPieces);
  writeSol("/work/best_sol.txt");
  int best=bestPieces;
  // uncovered list
  static int unc[NC];
  long iter=0;
  int r=rad;
  while(time(NULL)-t0<timeLimit){
    iter++;
    // collect uncovered
    int nu=0;
    for(int c=0;c<NC;c++) if(!grid[c]) unc[nu++]=c;
    if(nu==0) break;
    int tgt=unc[rand()%nu];
    int tx=tgt%N, ty=tgt/N;
    int gx0=tx-r, gx1=tx+r, gy0=ty-r, gy1=ty+r;
    if(gx0<0)gx0=0; if(gy0<0)gy0=0; if(gx1>N-1)gx1=N-1; if(gy1>N-1)gy1=N-1;
    solveWindow(gx0,gy0,gx1,gy1,nodeLimit,1);
    if(nadded<nkept){
      for(int i=0;i<nadded;i++) delPiece(addedSlots[i]);
      for(int i=0;i<nkept;i++) addPiece(keptPlids[i]);
    }
    int cur=countPieces();
    if(getenv("DBG")) fprintf(stderr,"it %ld wn %d nbest %d cur %d\n",iter,wn,nbest,cur);
    if(cur>best){
      best=cur;
      fprintf(stderr,"iter %ld pieces %d uncovered %d t=%ld\n",iter,best,NC-7*best,(long)(time(NULL)-t0));
      writeSol("/work/best_sol.txt");
    }
    if(iter%200==0){
      int nu2=0; for(int c=0;c<NC;c++) if(!grid[c]) nu2++;
      if(nu2>=NC-7*best-0) { /* stuck: enlarge radius a bit randomly */ }
      r=rad+(rand()%3);
    }
  }
  fprintf(stderr,"final pieces %d\n",countPieces());
  if(countPieces()>=best) writeSol("/work/best_sol.txt");
  return 0;
}

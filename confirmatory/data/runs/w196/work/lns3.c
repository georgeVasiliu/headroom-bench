// Final packer: multi-restart randomized greedy + LNS (window re-tiling with seeded bound)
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
static int *cellStart,*plIdx;

static int grid[NC];
static int slotPl[MAXSLOT],slotAlive[MAXSLOT];
static int freeSlots[MAXSLOT]; static int nfree=0;
static int nslots=0;

static int t0,timeLimit,floorScore=0;

static int cmpint(const void*a,const void*b){return *(const int*)a-*(const int*)b;}

static void buildPlacements(void){
  int shapes[8][PS]; int ns=0;
  int cur[PS][2],tmp[PS][2];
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
  pl=malloc(sizeof(int)*PS*NC*8);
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
}

static int bestPl[MAXSLOT],bestN=0;
static void snapshot(void){
  bestN=0;
  for(int s=0;s<nslots;s++) if(slotAlive[s]) bestPl[bestN++]=slotPl[s];
}
static void writeBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<bestN;i++){int p=bestPl[i];
    for(int k=0;k<PS;k++){int c=pl[p][k];fprintf(f,"%d %d ",c%N,c/N);}
    fprintf(f,"\n");}
  fclose(f);
}
static int countPieces(void){int c=0;for(int s=0;s<nslots;s++)if(slotAlive[s])c++;return c;}
static void writeSol(const char*path){
  FILE*f=fopen(path,"w"); int cnt=0;
  for(int s=0;s<nslots;s++) if(slotAlive[s]){
    int p=slotPl[s];
    for(int k=0;k<PS;k++){int c=pl[p][k];fprintf(f,"%d %d ",c%N,c/N);}
    fprintf(f,"\n"); cnt++;
  }
  fclose(f);
  fprintf(stderr,"wrote %s pieces %d t=%d\n",path,cnt,(int)(time(NULL)-t0));
}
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
static void clearAll(void){
  memset(grid,0,sizeof(grid)); nslots=0; nfree=0;
}

// ---------------- window exact solver ----------------
static int wmap[NC];
static int wcell[1024];
static int wn=0,wfree;
static signed char wcov[1024];
static int curChosen[80],ncur,bestChosen[80],nbest;
static long long wnodes,wnodeLimit;

static int placeOK(int p){
  for(int k=0;k<PS;k++){int li=wmap[pl[p][k]]; if(li<0||wcov[li]) return 0;}
  return 1;
}
static void wdfs(void){
  if(++wnodes>wnodeLimit) return;
  int i=0; while(i<wn&&wcov[i]) i++;
  if(i==wn){ if(ncur>nbest){nbest=ncur;memcpy(bestChosen,curChosen,sizeof(int)*ncur);} return; }
  if(ncur+wfree/PS<=nbest) return;
  int g=wcell[i];
  int s0=cellStart[g],s1=cellStart[g+1],n=s1-s0;
  int ord[64];
  for(int k=0;k<n;k++) ord[k]=plIdx[s0+k];
  for(int k=n-1;k>0;k--){int j=rand()%(k+1);int t=ord[k];ord[k]=ord[j];ord[j]=t;}
  for(int k=0;k<n;k++){
    int p=ord[k];
    if(!placeOK(p)) continue;
    for(int q=0;q<PS;q++) wcov[wmap[pl[p][q]]]=1;
    wfree-=PS; curChosen[ncur++]=p;
    wdfs();
    ncur--; wfree+=PS;
    for(int q=0;q<PS;q++) wcov[wmap[pl[p][q]]]=0;
    if(wnodes>wnodeLimit) return;
  }
  wcov[i]=1; wfree--;                 // leave this cell empty
  wdfs();
  wfree++; wcov[i]=0;
}

static int keptPlids[MAXSLOT],nkept;
static int addedSlots[128],nadded;

static void solveWindow(int gx0,int gy0,int gx1,int gy1,int nodeLimit){
  static int mark[MAXSLOT]; static int stamp=0; stamp++;
  int slist[MAXSLOT],nslot=0;
  for(int y=gy0;y<=gy1;y++) for(int x=gx0;x<=gx1;x++){
    int c=y*N+x,s=grid[c];
    if(s&&mark[s-1]!=stamp){mark[s-1]=stamp;slist[nslot++]=s-1;}
  }
  static int keep[MAXSLOT][PS];
  nkept=0;
  for(int i=0;i<nslot;i++){int p=slotPl[slist[i]];keptPlids[nkept++]=p;for(int k=0;k<PS;k++)keep[i][k]=pl[p][k];}
  for(int i=0;i<nslot;i++) delPiece(slist[i]);
  for(int i=0;i<NC;i++) wmap[i]=-1;
  wn=0;
  for(int y=gy0;y<=gy1;y++) for(int x=gx0;x<=gx1;x++){
    int c=y*N+x;
    if(!grid[c]&&wmap[c]<0){wmap[c]=wn;wcell[wn++]=c;}
  }
  for(int i=0;i<nslot;i++) for(int k=0;k<PS;k++){
    int c=keep[i][k];
    if(wmap[c]<0){wmap[c]=wn;wcell[wn++]=c;}
  }
  if(wn>1024){fprintf(stderr,"wn overflow\n");exit(1);}
  wfree=wn; memset(wcov,0,wn);
  ncur=0; nbest=nkept; memcpy(bestChosen,keptPlids,sizeof(int)*nkept);
  wnodes=0; wnodeLimit=nodeLimit;
  wdfs();
  nadded=0;
  for(int i=0;i<nbest;i++){int sl=addPiece(bestChosen[i]);if(sl>=0)addedSlots[nadded++]=sl;}
}

int main(int argc,char**argv){
  int seed=argc>1?atoi(argv[1]):1;
  timeLimit=argc>2?atoi(argv[2]):20;
  int rad=argc>3?atoi(argv[3]):5;
  int nodeLimit=argc>4?atoi(argv[4]):200000;
  floorScore=argc>5?atoi(argv[5]):0;
  srand(seed); t0=time(NULL);
  buildPlacements();
  int greedyEnd=timeLimit/3;
  int best=0;
  // ---- multi-restart randomized greedy ----
  long long restarts=0;
  while((int)(time(NULL)-t0)<=greedyEnd){
    restarts++;
    clearAll();
    for(int c=0;c<NC;c++){
      if(grid[c]) continue;
      int s0=cellStart[c],s1=cellStart[c+1],n=s1-s0;
      int st=rand()%n, placed=0;
      for(int k=0;k<n&&!placed;k++){
        int p=plIdx[s0+(st+k)%n];
        if(addPiece(p)>=0) placed=1;
      }
    }
    int cur=countPieces();
    if(cur>best){ best=cur; snapshot(); if(best>floorScore) writeBest("/work/lns_out.txt"); }
  }
  fprintf(stderr,"greedy phase done restarts %lld best %d\n",restarts,best);
  clearAll();
  for(int i=0;i<bestN;i++) addPiece(bestPl[i]);
  // ---- LNS ----
  static int unc[NC];
  long iter=0;
  while((int)(time(NULL)-t0)<timeLimit){
    iter++;
    int nu=0;
    for(int c=0;c<NC;c++) if(!grid[c]) unc[nu++]=c;
    if(nu==0) break;
    int tgt=unc[rand()%nu];
    int tx=tgt%N,ty=tgt/N;
    int r=rad+(rand()%2);
    int gx0=tx-r,gx1=tx+r,gy0=ty-r,gy1=ty+r;
    if(gx0<0)gx0=0; if(gy0<0)gy0=0; if(gx1>N-1)gx1=N-1; if(gy1>N-1)gy1=N-1;
    solveWindow(gx0,gy0,gx1,gy1,nodeLimit);
    int cur=countPieces();
    if(cur>best){ best=cur; snapshot(); if(best>floorScore) writeBest("/work/lns_out.txt"); }
  }
  fprintf(stderr,"final best %d after %ld iters\n",best,iter);
  return 0;
}

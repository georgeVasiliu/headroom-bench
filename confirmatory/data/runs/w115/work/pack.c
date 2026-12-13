#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H,N;
static int pl[60000][7];
static int np=0;
static int *cellStart,*cellCnt;
static unsigned char occ[3000];
static int freeCount;
static int pieces,holesUsed,T,Hb;
static int solc[400][7];
static int solHole[400]; /* hole cell for step */
static long long nodes=0,nodeLimit=0;
static int found=0;
static int bestPieces=0; static int bestSol[400][7]; static int bestHoles[400]; static int bestNH=0;
static int rnd=12345;
static int rndseed=12345;
static int shuffl=0;
static int verbose=0;

static int rndnext(){ rnd = rnd*1103515245+12345; return (rnd>>8)&0x7fffffff; }

static int rec(int i){
  nodes++;
  if(nodeLimit && nodes>nodeLimit) return 0;
  while(i<N && occ[i]) i++;
  if(pieces + freeCount/7 < T) return 0;
  if(pieces==T){
    found=1;
    return 1;
  }
  if(i>=N) return 0;
  int s=cellStart[i], e=s+cellCnt[i];
  int ord[64]; int m=0;
  for(int k=s;k<e;k++) ord[m++]=k;
  if(shuffl){ for(int k=m-1;k>0;k--){int j=rndnext()%(k+1); int t=ord[k];ord[k]=ord[j];ord[j]=t;} }
  for(int k=0;k<m;k++){
    int p=ord[k];
    int *c=pl[p];
    if(occ[c[0]]||occ[c[1]]||occ[c[2]]||occ[c[3]]||occ[c[4]]||occ[c[5]]||occ[c[6]]) continue;
    for(int t=0;t<7;t++) occ[c[t]]=1;
    freeCount-=7; pieces++;
    for(int t=0;t<7;t++) solc[pieces-1][t]=c[t];
    solHole[pieces-1]=-1;
    if(rec(i+1)) return 1;
    pieces--; freeCount+=7;
    for(int t=0;t<7;t++) occ[c[t]]=0;
  }
  if(holesUsed<Hb){
    occ[i]=1; holesUsed++; freeCount--;
    solc[pieces][0]=i; solHole[pieces]=i;
    if(rec(i+1)) return 1;
    holesUsed--; freeCount++; occ[i]=0;
  }
  return 0;
}

/* record partial best */
static void saveBest(){
  if(pieces>bestPieces){ bestPieces=pieces; }
}

int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]); T=atoi(argv[3]);
  nodeLimit=atoll(argv[4]);
  if(argc>5) rndseed=atoi(argv[5]);
  if(argc>6) shuffl=atoi(argv[6]);
  N=W*H;
  Hb=N-7*T;
  cellStart=malloc(sizeof(int)*(N+1)); cellCnt=calloc(N+1,sizeof(int));
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int ns=0;
  int cur[7][2];
  for(int t=0;t<7;t++){cur[t][0]=base[t][0];cur[t][1]=base[t][1];}
  for(int r=0;r<4;r++){
    /* rotate */
    int nx[7][2];
    for(int t=0;t<7;t++){nx[t][0]=cur[t][1];nx[t][1]=-cur[t][0];}
    for(int t=0;t<7;t++){cur[t][0]=nx[t][0];cur[t][1]=nx[t][1];}
    for(int f=0;f<2;f++){
      int s[7][2];
      for(int t=0;t<7;t++){ s[t][0]= f? -cur[t][0]:cur[t][0]; s[t][1]=cur[t][1]; }
      int mx=0,my=0; for(int t=0;t<7;t++){ if(s[t][0]<mx)mx=s[t][0]; if(s[t][1]<my)my=s[t][1]; }
      for(int t=0;t<7;t++){ s[t][0]-=mx; s[t][1]-=my; }
      /* dedupe */
      int dup=0;
      for(int u=0;u<ns && !dup;u++){
        int used[7]={0}; int ok=1;
        for(int t=0;t<7;t++){ int f2=0; for(int v=0;v<7;v++) if(!used[v]&&shapes[u][v][0]==s[t][0]&&shapes[u][v][1]==s[t][1]){used[v]=1;f2=1;break;} if(!f2){ok=0;break;} }
        if(ok) dup=1;
      }
      if(!dup){ for(int t=0;t<7;t++){shapes[ns][t][0]=s[t][0];shapes[ns][t][1]=s[t][1];} ns++; }
    }
  }
  /* enumerate placements, anchor = min index cell */
  np=0;
  for(int si=0;si<ns;si++){
    for(int oy=0;oy<H;oy++)for(int ox=0;ox<W;ox++){
      int idx[7]; int ok=1;
      for(int t=0;t<7;t++){ int x=ox+shapes[si][t][0], y=oy+shapes[si][t][1]; if(x<0||x>=W||y<0||y>=H){ok=0;break;} idx[t]=y*W+x; }
      if(!ok) continue;
      int mn=idx[0]; for(int t=1;t<7;t++) if(idx[t]<mn)mn=idx[t];
      int allbig=1; for(int t=0;t<7;t++) if(idx[t]<mn) allbig=0;
      /* we only need anchor placements: mn is a cell of the piece and is the min */
      for(int t=0;t<7;t++) pl[np][t]=idx[t];
      /* move mn to position 0 */
      for(int t=0;t<7;t++) if(pl[np][t]==mn){ int tmp=pl[np][0]; pl[np][0]=mn; pl[np][t]=tmp; break; }
      cellCnt[mn]++; np++;
      if(np>=60000){ fprintf(stderr,"too many placements\n"); return 1; }
    }
  }
  /* build cellStart by counting sort */
  int acc=0;
  for(int i=0;i<N;i++){ cellStart[i]=acc; acc+=cellCnt[i]; }
  int *fill=malloc(sizeof(int)*N); for(int i=0;i<N;i++) fill[i]=cellStart[i];
  static int pl2[60000][7];
  for(int p=0;p<np;p++){ int a=pl[p][0]; int q=fill[a]++; for(int t=0;t<7;t++) pl2[q][t]=pl[p][t]; }
  memcpy(pl,pl2,sizeof(int)*7*np);
  if(argc>7) verbose=atoi(argv[7]);
  freeCount=N;
  rnd=rndseed;
  clock_t t0=clock();
  int r=rec(0);
  double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
  if(r&&found){
    printf("FOUND T=%d nodes=%lld time=%.2f\n",T,nodes,el);
    printf("SOLUTION %d\n",pieces);
    for(int k=0;k<pieces;k++){
      for(int t=0;t<7;t++){ printf("%d %d", solc[k][t]%W, solc[k][t]/W); printf(t<6?" ":"\n"); }
    }
  } else {
    printf("NOTFOUND T=%d nodes=%lld time=%.2f\n",T,nodes,el);
  }
  return 0;
}

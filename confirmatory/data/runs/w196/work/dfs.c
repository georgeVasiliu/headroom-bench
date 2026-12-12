// DFS packer for the heptomino, target exactly 4 holes on 47x47.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7

static int base[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

// placements: each is 7 cell indices (sorted ascending), all in board
static int (*pl)[PS];      // placement cell lists
static int npl = 0;
static int *cellStart;     // index into plIdx per cell
static int *plIdx;         // placement ids grouped by covered cell

static signed char grid[NC];  // 0 empty, 1 piece, 2 hole
static int holesLeft = 4;
static int pieces = 0;
static int bestPieces = 0;
static int bestGrid[NC];
static long long nodes = 0, nodeLimit = 0;
static int timeLimit = 0;
static time_t t0;
static int found = 0;
static int randOrder = 0;
static int useComp = 1;

static int cmpint(const void*a,const void*b){return (*(const int*)a)-(*(const int*)b);}

static void buildPlacements(void){
  int shapes[8][PS]; int ns=0;
  int cur[PS][2], tmp[PS][2];
  for(int i=0;i<PS;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<PS;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
    for(int m=0;m<2;m++){
      int s[PS][2];
      for(int i=0;i<PS;i++){ s[i][0]= m? -cur[i][0]:cur[i][0]; s[i][1]=cur[i][1]; }
      int mnx=99,mny=99;
      for(int i=0;i<PS;i++){ if(s[i][0]<mnx)mnx=s[i][0]; if(s[i][1]<mny)mny=s[i][1]; }
      for(int i=0;i<PS;i++){ s[i][0]-=mnx; s[i][1]-=mny; }
      // normalize & sort
      int cc[PS]; for(int i=0;i<PS;i++) cc[i]=s[i][1]*N+s[i][0];
      qsort(cc,PS,sizeof(int),cmpint);
      int dup=0;
      for(int k=0;k<ns;k++){ if(memcmp(shapes[k],cc,sizeof(cc))==0){dup=1;break;} }
      if(!dup){ memcpy(shapes[ns],cc,sizeof(cc)); ns++; }
    }
  }
  fprintf(stderr,"orientations: %d\n",ns);
  pl = malloc(sizeof(int)*PS*NC*8);
  int cap = NC*8; npl=0;
  cellStart = calloc(NC+1,sizeof(int));
  int *cnt = calloc(NC,sizeof(int));
  for(int s=0;s<ns;s++){
    // bounding box
    int mx=0,my=0;
    for(int i=0;i<PS;i++){int x=shapes[s][i]%N,y=shapes[s][i]/N; if(x>mx)mx=x; if(y>my)my=y;}
    for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
      int cells[PS];
      for(int i=0;i<PS;i++){int x=shapes[s][i]%N+ox,y=shapes[s][i]/N+oy; cells[i]=y*N+x;}
      if(npl>=cap){fprintf(stderr,"overflow\n");exit(1);}
      qsort(cells,PS,sizeof(int),cmpint);
      memcpy(pl[npl],cells,sizeof(cells));
      for(int i=0;i<PS;i++) cnt[cells[i]]++;
      npl++;
    }
  }
  for(int c=0;c<NC;c++) cellStart[c+1]=cellStart[c]+cnt[c];
  plIdx = malloc(sizeof(int)*cellStart[NC]);
  int *pos = malloc(sizeof(int)*NC); memcpy(pos,cellStart,sizeof(int)*NC);
  for(int p=0;p<npl;p++) for(int i=0;i<PS;i++) plIdx[pos[pl[p][i]]++]=p;
  free(pos);free(cnt);
  fprintf(stderr,"placements: %d\n",npl);
}

// component pruning: sum of (comp size mod 7) must equal holesLeft
static int compOK(void){
  static signed char seen[NC];
  memset(seen,0,NC);
  int sum=0;
  static int stack[NC];
  for(int s=0;s<NC;s++){
    if(grid[s]!=0||seen[s]) continue;
    int sp=0; stack[sp++]=s; seen[s]=1; int sz=0;
    while(sp){
      int c=stack[--sp]; sz++;
      int x=c%N,y=c/N;
      int nb[4];
      int k=0;
      if(x>0)nb[k++]=c-1; if(x<N-1)nb[k++]=c+1; if(y>0)nb[k++]=c-N; if(y<N-1)nb[k++]=c+N;
      for(int i=0;i<k;i++){int d=nb[i]; if(grid[d]==0&&!seen[d]){seen[d]=1;stack[sp++]=d;}}
    }
    sum += sz%7;
  }
  return sum==holesLeft;
}

static int empties=NC;
static int orderBuf[NC*2];

// piece list to output
static int solPieces[400]; static int nsol=0;
static int chosen[400];

static void writeSol(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<nsol;i++){
    int p=chosen[i];
    for(int k=0;k<PS;k++){ int c=pl[p][k]; fprintf(f,"%d %d ",c%N,c/N); }
    fprintf(f,"\n");
  }
  fclose(f);
}

static int dfs(int start){
  nodes++;
  if((nodes&0xFFFFF)==0){
    if(nodeLimit && nodes>nodeLimit) return -1;
    if(timeLimit && time(NULL)-t0>timeLimit) return -1;
  }
  int c=start;
  while(c<NC && grid[c]!=0) c++;
  if(c==NC){
    if(holesLeft==0){ nsol=pieces; return 1; }
    return 0;
  }
  // prune by components
  if(useComp && !compOK()) return 0;
  int s0=cellStart[c], s1=cellStart[c+1];
  int ord[64]; int n=s1-s0;
  for(int i=0;i<n;i++) ord[i]=plIdx[s0+i];
  if(randOrder){ for(int i=n-1;i>0;i--){int j=rand()%(i+1); int t=ord[i];ord[i]=ord[j];ord[j]=t;} }
  for(int i=0;i<n;i++){
    int p=ord[i];
    int ok=1;
    for(int k=0;k<PS;k++) if(grid[pl[p][k]]!=0){ok=0;break;}
    if(!ok) continue;
    for(int k=0;k<PS;k++) grid[pl[p][k]]=1;
    chosen[pieces]=p; pieces++;
    int r=dfs(c);
    if(r==1) return 1;
    if(r==-1) return -1;
    pieces--; 
    for(int k=0;k<PS;k++) grid[pl[p][k]]=0;
  }
  if(holesLeft>0){
    holesLeft--; grid[c]=2;
    int r=dfs(c+1);
    if(r==1) return 1;
    if(r==-1) return -1;
    grid[c]=0; holesLeft++;
  }
  return 0;
}

int main(int argc,char**argv){
  int seed = argc>1?atoi(argv[1]):1;
  timeLimit = argc>2?atoi(argv[2]):60;
  nodeLimit = argc>3?atoll(argv[3]):0;
  int rnd = argc>4?atoi(argv[4]):0;
  if(argc>5) useComp=atoi(argv[5]);
  srand(seed); randOrder=rnd;
  t0=time(NULL);
  buildPlacements();
  memset(grid,0,NC);
  int r=dfs(0);
  fprintf(stderr,"result %d nodes %lld pieces %d time %ld\n",r,nodes,pieces,(long)(time(NULL)-t0));
  if(r==1){ writeSol("/work/best_sol.txt"); printf("OK %d\n",pieces); }
  return 0;
}

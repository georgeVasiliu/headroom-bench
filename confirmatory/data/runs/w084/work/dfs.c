#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int pcells[MAXP][7];
static int NP=0;
static int cellstart[NC+1];
static int *celllist;
static char freec[NC];
static int placed[400]; static int nplaced;
static int holesBudget; static int holesUsed;
static int found=0;
static long long nodes=0, nodelimit=0;
static double tlimit; static double t0;
static int bestHoles=99999; static int bestPl[400]; static int bestN=0;
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static double now(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec/1e9; }

static int dfs(int start){
  if(++nodes>nodelimit) return 0;
  if((nodes&4095)==0 && now()-t0>tlimit){ nodelimit=0; return 0; }
  if(nodelimit==0) return 0;
  int c=-1;
  for(int i=start;i<NC;i++) if(freec[i]){ c=i; break; }
  if(c<0){
    /* all covered */
    int h=holesUsed;
    if(h<bestHoles){ bestHoles=h; bestN=nplaced; memcpy(bestPl,placed,sizeof(int)*nplaced);
      fprintf(stderr,"  found holes=%d pieces=%d nodes=%lld t=%.1f\n",h,nplaced,nodes,now()-t0); }
    return 1;
  }
  /* candidates */
  int cand[64], nc=0;
  for(int k=cellstart[c];k<cellstart[c+1];k++){
    int p=celllist[k];
    int ok=1;
    for(int j=0;j<7;j++) if(!freec[pcells[p][j]]){ok=0;break;}
    if(ok) cand[nc++]=p;
  }
  /* shuffle */
  for(int i=nc-1;i>0;i--){ int j=rndi(i+1); int t=cand[i];cand[i]=cand[j];cand[j]=t; }
  int saved[7];
  for(int i=0;i<nc;i++){
    int p=cand[i];
    for(int j=0;j<7;j++){ saved[j]=freec[pcells[p][j]]; freec[pcells[p][j]]=0; }
    placed[nplaced++]=p;
    if(dfs(c+1)) return 1;
    nplaced--;
    for(int j=0;j<7;j++) freec[pcells[p][j]]=1;
    if(nodelimit==0) return 0;
  }
  if(holesUsed<holesBudget){
    holesUsed++;
    freec[c]=0;
    if(dfs(c+1)) return 1;
    freec[c]=1;
    holesUsed--;
  }
  return 0;
}

int main(int argc,char**argv){
  double tl = (argc>1)? atof(argv[1]) : 30.0;
  holesBudget = (argc>2)? atoi(argv[2]) : 39;
  if(argc>3) rs = 1000000007ULL*(unsigned)atoi(argv[3])+12345;
  nodelimit = (argc>4)? atoll(argv[4]) : 2000000000000LL;
  tlimit=tl; t0=now();
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int nshapes=0;
  int cur[7][2], tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int rot=0;rot<4;rot++){
    for(int mir=0;mir<2;mir++){
      for(int i=0;i<7;i++){ tmp[i][0]= mir? -cur[i][0] : cur[i][0]; tmp[i][1]=cur[i][1]; }
      int mx=999,my=999;
      for(int i=0;i<7;i++){ if(tmp[i][0]<mx)mx=tmp[i][0]; if(tmp[i][1]<my)my=tmp[i][1]; }
      int norm[7][2];
      for(int i=0;i<7;i++){ norm[i][0]=tmp[i][0]-mx; norm[i][1]=tmp[i][1]-my; }
      for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){
        if(norm[b][0]<norm[a][0]||(norm[b][0]==norm[a][0]&&norm[b][1]<norm[a][1])){
          int t=norm[a][0];norm[a][0]=norm[b][0];norm[b][0]=t;
          t=norm[a][1];norm[a][1]=norm[b][1];norm[b][1]=t;}
      }
      int dup=0;
      for(int s=0;s<nshapes;s++){int eq=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=norm[i][0]||shapes[s][i][1]!=norm[i][1]){eq=0;break;} if(eq){dup=1;break;}}
      if(!dup){ for(int i=0;i<7;i++){shapes[nshapes][i][0]=norm[i][0];shapes[nshapes][i][1]=norm[i][1];} nshapes++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
  }
  for(int s=0;s<nshapes;s++){
    int maxx=0,maxy=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>maxx)maxx=shapes[s][i][0];if(shapes[s][i][1]>maxy)maxy=shapes[s][i][1];}
    for(int dy=0;dy+maxy<N;dy++)for(int dx=0;dx+maxx<N;dx++){
      for(int i=0;i<7;i++) pcells[NP][i]=(shapes[s][i][1]+dy)*N+(shapes[s][i][0]+dx);
      NP++;
    }
  }
  for(int c=0;c<=NC;c++) cellstart[c]=0;
  for(int p=0;p<NP;p++) for(int i=0;i<7;i++) cellstart[pcells[p][i]+1]++;
  for(int c=0;c<NC;c++) cellstart[c+1]+=cellstart[c];
  celllist=malloc(sizeof(int)*(size_t)cellstart[NC]);
  int *fill=malloc(sizeof(int)*NC);
  for(int c=0;c<NC;c++) fill[c]=cellstart[c];
  for(int p=0;p<NP;p++) for(int i=0;i<7;i++){int c=pcells[p][i];celllist[fill[c]++]=p;}
  free(fill);

  memset(freec,1,NC); nplaced=0; holesUsed=0;
  int ok=dfs(0);
  fprintf(stderr,"ok=%d nodes=%lld t=%.1f bestHoles=%d bestN=%d\n",ok,nodes,now()-t0,bestHoles,bestN);
  if(bestN>0){
    char fn[128]; snprintf(fn,sizeof fn,"/work/dfs_%d.txt",bestHoles);
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestN;i++){ for(int j=0;j<7;j++){int c=pcells[bestPl[i]][j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
    fclose(f);
  }
  return 0;
}

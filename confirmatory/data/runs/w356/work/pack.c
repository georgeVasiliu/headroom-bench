#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int N;
static int NC;
#define K 7
#define MAXPL 60000

static int shp[8][K][2], ns;
static int pc[MAXPL][K], npl;
static int *cellStart, *cellList;
static unsigned char *cov;
static int sol[60000], soln;
static int best=0, bestsol[60000], bestn=0;
static long long nodes;
static int target, maxholes;
static unsigned rndstate;
static double tlimit;
static struct timespec t0;
static int stop=0;
static int fullsol=0;

static inline double elapsed(){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (t.tv_sec-t0.tv_sec)+1e-9*(t.tv_nsec-t0.tv_nsec); }
static inline unsigned rnd(){ rndstate = rndstate*1103515245u+12345u; return (rndstate>>8); }

static int dfs(int pieces,int holes,int freec,int first)
{
  if(((++nodes)&0x3FFFF)==0){ if(elapsed()>tlimit){stop=1;} }
  if(stop) return 0;
  if(pieces + freec/K < target) return 0;
  int i=first;
  while(i<NC && cov[i]) i++;
  if(i==NC){
     if(pieces>best){
        best=pieces; bestn=soln; memcpy(bestsol,sol,soln*sizeof(int));
        fprintf(stderr,"[best %d] nodes=%lld t=%.1f\n",best,nodes,elapsed());
     }
     if(best>=target) {fullsol=1; stop=1; return 1;}
     return 0;
  }
  for(int j=cellStart[i];j<cellStart[i+1];j++){
     int p=cellList[j];
     int ok=1;
     for(int t=0;t<K;t++) if(cov[pc[p][t]]) {ok=0;break;}
     if(!ok) continue;
     for(int t=0;t<K;t++) cov[pc[p][t]]=1;
     sol[soln++]=p;
     if(dfs(pieces+1,holes,freec-K,i)) return 1;
     soln--;
     for(int t=0;t<K;t++) cov[pc[p][t]]=0;
     if(stop) return 0;
  }
  if(holes<maxholes){
     cov[i]=2;
     if(dfs(pieces,holes+1,freec,i)) return 1;
     cov[i]=0;
  }
  return 0;
}

int main(int argc,char**argv)
{
  N = argc>1?atoi(argv[1]):47;
  target = argc>2?atoi(argv[2]):315;
  maxholes = argc>3?atoi(argv[3]):4;
  tlimit = argc>4?atof(argv[4]):20.0;
  rndstate = argc>5?(unsigned)atoi(argv[5]):12345u;
  clock_gettime(CLOCK_MONOTONIC,&t0);
  NC=N*N;
  int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  /* build 8 orientations */
  int cur[7][2],tmp[7][2];
  for(int i=0;i<7;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
  ns=0;
  for(int r=0;r<4;r++){
    for(int t=0;t<7;t++){tmp[t][0]=cur[t][1];tmp[t][1]=-cur[t][0];}
    for(int t=0;t<7;t++){cur[t][0]=tmp[t][0];cur[t][1]=tmp[t][1];}
    for(int refl=0;refl<2;refl++){
      int s[7][2]; for(int t=0;t<7;t++){s[t][0]=refl?-cur[t][0]:cur[t][0]; s[t][1]=cur[t][1];}
      int mx=1000,my=1000;
      for(int t=0;t<7;t++){ if(s[t][0]<mx)mx=s[t][0]; if(s[t][1]<my)my=s[t][1]; }
      for(int t=0;t<7;t++){s[t][0]-=mx;s[t][1]-=my;}
      /* dedupe */
      int dup=0;
      for(int q=0;q<ns;q++){
        int same=1; int used[7]={0};
        for(int a=0;a<7&&same;a++){int f=0; for(int b=0;b<7;b++) if(!used[b]&&shp[q][b][0]==s[a][0]&&shp[q][b][1]==s[a][1]){used[b]=1;f=1;break;} if(!f)same=0;}
        if(same){dup=1;break;}
      }
      if(!dup){ for(int t=0;t<7;t++){shp[ns][t][0]=s[t][0];shp[ns][t][1]=s[t][1];} ns++; }
    }
  }
  /* placements */
  npl=0;
  for(int o=0;o<ns;o++){
    int w=0,h=0;
    for(int t=0;t<7;t++){ if(shp[o][t][0]+1>w)w=shp[o][t][0]+1; if(shp[o][t][1]+1>h)h=shp[o][t][1]+1; }
    for(int dx=0;dx+w<=N;dx++) for(int dy=0;dy+h<=N;dy++){
      for(int t=0;t<7;t++) pc[npl][t]= (shp[o][t][1]+dy)*N + shp[o][t][0]+dx;
      npl++;
    }
  }
  fprintf(stderr,"N=%d orient=%d placements=%d target=%d holes=%d\n",N,ns,npl,target,maxholes);
  /* CSR */
  cellStart=calloc(NC+1,sizeof(int));
  for(int p=0;p<npl;p++) for(int t=0;t<7;t++) cellStart[pc[p][t]+1]++;
  for(int i=0;i<NC;i++) cellStart[i+1]+=cellStart[i];
  cellList=malloc(sizeof(int)*cellStart[NC]);
  int *fill=malloc(sizeof(int)*NC);
  for(int i=0;i<NC;i++) fill[i]=cellStart[i];
  for(int p=0;p<npl;p++) for(int t=0;t<7;t++) cellList[fill[pc[p][t]]++]=p;
  cov=calloc(NC,1);
  /* shuffle each cell's placement list */
  for(int i=0;i<NC;i++){
     for(int a=cellStart[i+1]-1;a>cellStart[i];a--){
        int b=cellStart[i] + rnd()%(a-cellStart[i]+1);
        int tmpv=cellList[a]; cellList[a]=cellList[b]; cellList[b]=tmpv;
     }
  }
  dfs(0,0,NC,0);
  fprintf(stderr,"done nodes=%lld best=%d t=%.2f\n",nodes,best,elapsed());
  /* write solution */
  FILE*f=fopen(argc>6?argv[6]:"out.txt","w");
  for(int s=0;s<bestn;s++){
     int p=bestsol[s];
     for(int t=0;t<7;t++) fprintf(f,"%d %d ",pc[p][t]%N,pc[p][t]/N);
     fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}

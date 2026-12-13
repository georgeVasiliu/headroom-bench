#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
#define DX 7
#define DY 8
#define DZ 9

static int nbr[N][6];
static int cnt[N];
static char inpath[N];
static int path[N];
static int plen;
static int best;
static int bestpath[N];
static long long nodes;
static long long nodeLimit;
static double t0;
static double timeLimit;

static inline int idx(int x,int y,int z){ return x + DX*(y + DY*z); }

static unsigned long long rngstate = 88172645463325252ULL;
static inline unsigned long long rnd(){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
  return rngstate;
}

static void save(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<best;i++){
    int v=bestpath[i];
    int x=v%DX, y=(v/DX)%DY, z=v/(DX*DY);
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

static void build(void){
  for(int z=0;z<DZ;z++)for(int y=0;y<DY;y++)for(int x=0;x<DX;x++){
    int v=idx(x,y,z); int k=0;
    nbr[v][k++]=idx((x+1)%DX,y,z);
    nbr[v][k++]=idx((x+DX-1)%DX,y,z);
    nbr[v][k++]=idx(x,(y+1)%DY,z);
    nbr[v][k++]=idx(x,(y+DY-1)%DY,z);
    nbr[v][k++]=idx(x,y,(z+1)%DZ);
    nbr[v][k++]=idx(x,y,(z+DZ-1)%DZ);
  }
}

static int dfs(void){
  if(nodes++>nodeLimit) return 1;
  if(plen>best){ best=plen; memcpy(bestpath,path,sizeof(int)*plen); save(); }
  if((nodes&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC > timeLimit) { nodeLimit=-1; return 1; }
  int u=path[plen-1];
  int cand[6],score[6],nc=0;
  for(int k=0;k<6;k++){
    int w=nbr[u][k];
    if(inpath[w]||cnt[w]!=1) continue;
    int sc=0;
    for(int j=0;j<6;j++){
      int z=nbr[w][j];
      if(!inpath[z]&&cnt[z]==0) sc++;
    }
    cand[nc]=w; score[nc]=sc; nc++;
  }
  if(nc==0) return 0;
  /* sort by score ascending, random tie-break */
  for(int i=1;i<nc;i++){
    int c=cand[i], s=score[i], j=i-1;
    while(j>=0 && (score[j]>s || (score[j]==s && (rnd()&1)))){ cand[j+1]=cand[j]; score[j+1]=score[j]; j--; }
    cand[j+1]=c; score[j+1]=s;
  }
  for(int i=0;i<nc;i++){
    int w=cand[i];
    inpath[w]=1; path[plen++]=w;
    for(int j=0;j<6;j++){ int z=nbr[w][j]; if(!inpath[z]) cnt[z]++; }
    int ab=dfs();
    plen--;
    inpath[w]=0;
    for(int j=0;j<6;j++){ int z=nbr[w][j]; if(!inpath[z]) cnt[z]--; }
    if(ab) return 1;
  }
  return 0;
}

static void reset(int start){
  memset(cnt,0,sizeof(cnt));
  memset(inpath,0,sizeof(inpath));
  plen=0;
  inpath[start]=1; path[plen++]=start;
  for(int j=0;j<6;j++) cnt[nbr[start][j]]++;
  if(plen>best){best=plen;memcpy(bestpath,path,sizeof(int)*plen);}
}

int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):30.0;
  long long nl = argc>2?atoll(argv[2]):100000000LL;
  if(argc>3) rngstate = (unsigned long long)atoll(argv[3])*2654435761ULL+12345ULL;
  build();
  t0=clock(); timeLimit=tl; best=0;
  /* load existing best if any */
  FILE*f=fopen("/work/best.txt","r");
  if(f){ int x,y,z; while(fscanf(f,"%d %d %d",&x,&y,&z)==3 && best<N){ bestpath[best++]=idx(x,y,z);} fclose(f);}
  long long total=0; int rounds=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tl){
    int start;
    if(best>=4 && (rnd()%3)!=0){
      /* restart from random prefix of best */
      int k = (int)(rnd()%best);
      reset(bestpath[0]);
      /* rebuild prefix */
      /* redo: reset then add bestpath[1..k] */
      int ok=1;
      for(int i=1;i<=k;i++){
        int w=bestpath[i];
        if(inpath[w]||cnt[w]!=1){ok=0;break;}
        inpath[w]=1; path[plen++]=w;
        for(int j=0;j<6;j++){int z=nbr[w][j]; if(!inpath[z]) cnt[z]++;}
      }
      if(!ok) continue;
    } else {
      start=(int)(rnd()%N);
      reset(start);
    }
    nodes=0; nodeLimit=nl;
    dfs();
    total+=nodes; rounds++;
  }
  save();
  printf("best=%d rounds=%d nodes=%lld\n",best,rounds,total);
  return 0;
}

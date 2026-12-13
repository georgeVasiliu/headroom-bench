#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define N 504

static int nb[N][6];
static int cnt[N];
static char inpath[N];
static int path[N];
static int bestpath[N], bestlen = 0;
static unsigned long long rs = 88172645463325252ULL;
static long long nodes, budget;
static int usebound = 0, heur = 0;
static clock_t t0g;
static int stamp[N], curstamp = 0;
static int q[N]; static char lvl[N];

static inline unsigned rnd(void){ rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 32); }

static void build(void){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int k=0;
    nb[v][k++]=(((x+1)%NX)*NY+y)*NZ+z;
    nb[v][k++]=(((x+NX-1)%NX)*NY+y)*NZ+z;
    nb[v][k++]=(x*NY+((y+1)%NY))*NZ+z;
    nb[v][k++]=(x*NY+((y+NY-1)%NY))*NZ+z;
    nb[v][k++]=(x*NY+y)*NZ+((z+1)%NZ);
    nb[v][k++]=(x*NY+y)*NZ+((z+NZ-1)%NZ);
  }
}

static void savebest(const char *fn){
  FILE *f=fopen(fn,"w");
  if(!f) return;
  for(int i=0;i<bestlen;i++){
    int v=bestpath[i]; int z=v%NZ; int t=v/NZ; int y=t%NY; int x=t/NY;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

/* upper bound: relaxed reachable count */
static int ubound(int depth, int v){
  curstamp++;
  int head=0,tail=0;
  q[tail++]=v; stamp[v]=curstamp; lvl[v]=0;
  int cntnew=0;
  while(head<tail){
    int u=q[head++];
    if(u!=v) cntnew++;
    if(lvl[u]==0 && u==v){
      for(int i=0;i<6;i++){ int w=nb[u][i]; if(stamp[w]==curstamp) continue; if(!inpath[w]&&cnt[w]==1){stamp[w]=curstamp;lvl[w]=0;q[tail++]=w;} }
    } else {
      for(int i=0;i<6;i++){ int w=nb[u][i]; if(stamp[w]==curstamp) continue; if(!inpath[w]&&cnt[w]==0){stamp[w]=curstamp;lvl[w]=1;q[tail++]=w;} }
    }
  }
  return depth + cntnew;
}

static void dfs(int depth, int v){
  if(depth>bestlen){ bestlen=depth; memcpy(bestpath,path,sizeof(int)*depth); savebest("/work/best.txt"); fprintf(stderr,"t=%.1f best=%d\n",((double)(clock()-t0g))/CLOCKS_PER_SEC,bestlen);}
  if(nodes>=budget) return;
  nodes++;
  if(usebound && ubound(depth,v)<=bestlen) return;
  int c[6], sc[6], n=0;
  for(int i=0;i<6;i++){ int w=nb[v][i]; if(!inpath[w] && cnt[w]==1) c[n++]=w; }
  if(n==0) return;
  for(int j=0;j<n;j++){
    int w=c[j]; int s=0;
    for(int i=0;i<6;i++){ int u=nb[w][i]; if(!inpath[u] && cnt[u]<=1) s++; }
    sc[j]=s;
  }
  for(int j=n-1;j>0;j--){ int k=rnd()%(unsigned)(j+1); int t=c[j];c[j]=c[k];c[k]=t; t=sc[j];sc[j]=sc[k];sc[k]=t; }
  if(heur==0) for(int j=1;j<n;j++){ int tc=c[j],ts=sc[j],k=j-1; while(k>=0&&sc[k]>ts){c[k+1]=c[k];sc[k+1]=sc[k];k--;} c[k+1]=tc; sc[k+1]=ts; }
  else if(heur==1) for(int j=1;j<n;j++){ int tc=c[j],ts=sc[j],k=j-1; while(k>=0&&sc[k]<ts){c[k+1]=c[k];sc[k+1]=sc[k];k--;} c[k+1]=tc; sc[k+1]=ts; }
  for(int j=0;j<n;j++){
    int w=c[j];
    inpath[w]=1; path[depth]=w;
    for(int i=0;i<6;i++) cnt[nb[w][i]]++;
    dfs(depth+1,w);
    for(int i=0;i<6;i++) cnt[nb[w][i]]--;
    inpath[w]=0;
    if(nodes>=budget) return;
  }
}

int main(int argc,char**argv){
  build();
  unsigned seed = argc>1?(unsigned)strtoul(argv[1],0,10):12345u;
  long long bud = argc>2?atoll(argv[2]):1000000LL;
  int restarts = argc>3?atoi(argv[3]):100;
  usebound = argc>4?atoi(argv[4]):0;
  double tlim = argc>5?atof(argv[5]):1e9;
  heur = argc>6?atoi(argv[6]):0;
  int startmode = argc>7?atoi(argv[7]):0;
  rs ^= ((unsigned long long)seed*2654435761ULL)|1;
  clock_t t0=clock(); t0g=t0;
  for(int r=0;r<restarts;r++){
    memset(cnt,0,sizeof(cnt)); memset(inpath,0,sizeof(inpath));
    int s = (startmode==0) ? (int)(rnd()%N) : 0;
    inpath[s]=1; path[0]=s;
    for(int i=0;i<6;i++) cnt[nb[s][i]]++;
    nodes=0; budget=bud;
    dfs(1,s);
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlim) break;
  }
  printf("best %d\n",bestlen);
  savebest("/work/best.txt");
  return 0;
}

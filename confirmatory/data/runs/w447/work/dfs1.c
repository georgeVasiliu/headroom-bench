#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int adj[N][6];
static int inpath[N], cnt[N];
static int path[N], best_path[N], best_m;
static long long budget;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static int m;

static void dfs(void){
  if(--budget < 0) return;
  if(m > best_m){ best_m = m; memcpy(best_path, path, sizeof(int)*m); }
  int head = path[m-1];
  int cl[6], key[6], nc=0;
  for(int k=0;k<6;k++){ int w=adj[head][k]; if(!inpath[w] && cnt[w]==1) cl[nc++]=w; }
  if(!nc) return;
  for(int i=0;i<nc;i++){
    int w=cl[i], dg=0;
    for(int k=0;k<6;k++){ int u=adj[w][k]; if(!inpath[u] && cnt[u]==0) dg++; }
    key[i]=dg;
  }
  for(int i=nc-1;i>0;i--){ int j=(int)(rnd()%(unsigned)(i+1)); int t=cl[i];cl[i]=cl[j];cl[j]=t; t=key[i];key[i]=key[j];key[j]=t; }
  for(int i=1;i<nc;i++){ int c=cl[i],kk=key[i],j=i-1; while(j>=0&&key[j]>kk){cl[j+1]=cl[j];key[j+1]=key[j];j--;} cl[j+1]=c;key[j+1]=kk; }
  for(int i=0;i<nc;i++){
    int w=cl[i];
    path[m++]=w; inpath[w]=1;
    for(int k=0;k<6;k++) cnt[adj[w][k]]++;
    dfs();
    m--; inpath[w]=0;
    for(int k=0;k<6;k++) cnt[adj[w][k]]--;
    if(budget<0) return;
  }
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<best_m;i++){
    int v=best_path[i];
    int x=v%7, y=(v/7)%8, z=v/56;
    fprintf(f,"%d %d %d\n",x,y,z);
  }
  fclose(f);
}

int main(int argc,char**argv){
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
  double tl = argc>2?atof(argv[2]):5.0;
  long long bpd = argc>3?atoll(argv[3]):20000;
  const char*out = argc>4?argv[4]:"best.txt";
  // build graph
  for(int z=0;z<9;z++)for(int y=0;y<8;y++)for(int x=0;x<7;x++){
    int i=x+7*(y+8*z), c=0;
    int nx[3][2]={{ (x+1)%7,(x+6)%7 },{ (y+1)%8,(y+7)%8 },{ (z+1)%9,(z+8)%9 }};
    adj[i][c++]=nx[0][0]+7*(y+8*z);
    adj[i][c++]=nx[0][1]+7*(y+8*z);
    adj[i][c++]=x+7*(nx[1][0]+8*z);
    adj[i][c++]=x+7*(nx[1][1]+8*z);
    adj[i][c++]=x+7*(y+8*nx[2][0]);
    adj[i][c++]=x+7*(y+8*nx[2][1]);
  }
  rs = seed*2654435761ULL + 1234567ULL; if(!rs) rs=1;
  clock_t t0=clock();
  long long restarts=0;
  best_m=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tl) break;
    restarts++;
    memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
    int s=(int)(rnd()%N);
    path[0]=s; m=1; inpath[s]=1;
    for(int k=0;k<6;k++) cnt[adj[s][k]]++;
    budget=bpd;
    dfs();
  }
  printf("best %d restarts %lld\n",best_m,restarts);
  save(out);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int NX,NY,NZ,N;
static int (*nb)[6];
static int *cnt;
static char *inpath, *allow;
static int *path;
static int *bestpath, bestlen = 0;
static unsigned long long rs = 88172645463325252ULL;
static long long nodes, budget;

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

static void dfs(int depth, int v){
  if(depth>bestlen){ bestlen=depth; memcpy(bestpath,path,sizeof(int)*depth); }
  if(nodes>=budget) return;
  nodes++;
  int c[6], sc[6], n=0;
  for(int i=0;i<6;i++){ int w=nb[v][i]; if(allow[w]&&!inpath[w] && cnt[w]==1) c[n++]=w; }
  if(n==0) return;
  for(int j=0;j<n;j++){ int w=c[j]; int s=0;
    for(int i=0;i<6;i++){ int u=nb[w][i]; if(allow[u]&&!inpath[u] && cnt[u]<=1) s++; } sc[j]=s; }
  for(int j=n-1;j>0;j--){ int k=rnd()%(unsigned)(j+1); int t=c[j];c[j]=c[k];c[k]=t; t=sc[j];sc[j]=sc[k];sc[k]=t; }
  for(int j=1;j<n;j++){ int tc=c[j],ts=sc[j],k=j-1; while(k>=0&&sc[k]>ts){c[k+1]=c[k];sc[k+1]=sc[k];k--;} c[k+1]=tc; sc[k+1]=ts; }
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
  NX=atoi(argv[1]); NY=atoi(argv[2]); NZ=atoi(argv[3]); N=NX*NY*NZ;
  double tlim=atof(argv[4]); long long bud=atoll(argv[5]);
  int maxk=atoi(argv[6]); int mode=atoi(argv[7]); unsigned seed=argc>8?(unsigned)atoi(argv[8]):1;
  nb=malloc(sizeof(int)*6*N); cnt=malloc(sizeof(int)*N); inpath=malloc(N); allow=malloc(N); path=malloc(sizeof(int)*N); bestpath=malloc(sizeof(int)*N);
  build();
  int na=0;
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=(x*NY+y)*NZ+z; int a=1;
    int s1=(x+y+z), s2=(x+2*y+3*z), s3=(x+y+2*z);
    switch(mode){
      case 0: a=1; break;
      case 1: a = (s1%3)!=2; break;
      case 2: a = (s1%4)<2; break;
      case 3: a = (s2%3)!=2; break;
      case 4: a = (s3%3)!=2; break;
      case 5: a = (s1%5)!=4; break;
      case 6: a = (s1%3)!=2 && 1; break;
    }
    allow[v]=a; na+=a;
  }
  rs^=((unsigned long long)seed*2654435761ULL)|1;
  clock_t t0=clock();
  bestlen=0;
  while(1){
    double el=((double)(clock()-t0))/CLOCKS_PER_SEC; if(el>tlim*0.3) break;
    memset(cnt,0,sizeof(int)*N); memset(inpath,0,N);
    int s; do{ s=rnd()%N; }while(!allow[s]);
    inpath[s]=1; path[0]=s;
    for(int i=0;i<6;i++) cnt[nb[s][i]]++;
    nodes=0; budget=bud; dfs(1,s);
  }
  long long iters=0;
  while(1){
    double el=((double)(clock()-t0))/CLOCKS_PER_SEC; if(el>tlim) break;
    iters++;
    int k=1+(int)(rnd()%(unsigned)maxk);
    int L=bestlen-k; if(L<1)L=1;
    memset(cnt,0,sizeof(int)*N); memset(inpath,0,N);
    for(int i=0;i<L;i++){ int w=bestpath[i]; path[i]=w; inpath[w]=1; for(int j=0;j<6;j++) cnt[nb[w][j]]++; }
    nodes=0; budget=bud; dfs(L,bestpath[L-1]);
  }
  printf("%dx%dx%d mode=%d allow=%d best=%d iters=%lld\n",NX,NY,NZ,mode,na,bestlen,iters);
  return 0;
}

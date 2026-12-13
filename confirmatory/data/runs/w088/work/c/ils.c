#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
#define CAP (2*NV+8)

static int nbr[NV][6];
static unsigned char inpath[NV];
static int cnt[NV];
static int arr[CAP];
static int lo, hi;              /* path = arr[lo..hi-1] */
static int bestglobal=0;
static int bar[CAP];            /* best path of current grow, absolute copy */
static int blo, bhi;
static long long nodes=0, growbudget=0, grownodes=0;
static double prand=0.0;
static int wdir=1;

static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static inline void coords(int v,int*c){int z=v%NZ;int t=v/NZ;int y=t%NY;int x=t/NY;c[0]=x;c[1]=y;c[2]=z;}

static void savepath(int*a,int l,int h){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=l;i<h;i++){int c[3];coords(a[i],c);fprintf(f,"%d %d %d\n",c[0],c[1],c[2]);}
  fclose(f);
}

static void grow(int depth){
  nodes++; grownodes++;
  if(depth>bestglobal){bestglobal=depth;savepath(arr,lo,hi);}
  if(depth> bhi-blo){blo=lo;bhi=hi;memcpy(bar+lo,arr+lo,sizeof(int)*(hi-lo));}
  if(grownodes>growbudget) return;
  int v=arr[hi-1];
  int c[6],key[6],nc=0;
  for(int k=0;k<6;k++){int u=nbr[v][k]; if(!inpath[u]&&cnt[u]==1){c[nc++]=u;}}
  if(nc==0) return;
  for(int i=0;i<nc;i++){
    int u=c[i],o=0;
    for(int k=0;k<6;k++){int w=nbr[u][k]; if(!inpath[w]&&cnt[w]==0)o++;}
    key[i]=o;
  }
  for(int i=nc-1;i>0;i--){int j=rand()%(i+1);int t=c[i];c[i]=c[j];c[j]=t;int tk=key[i];key[i]=key[j];key[j]=tk;}
  for(int i=1;i<nc;i++){
    int cu=c[i],ku=key[i],j=i-1;
    while(j>=0 && wdir*(key[j]-ku)>0){c[j+1]=c[j];key[j+1]=key[j];j--;}
    c[j+1]=cu;key[j+1]=ku;
  }
  int starti=0;
  if(prand>0 && (double)rand()/RAND_MAX < prand) starti=rand()%nc;
  for(int ii=0;ii<nc;ii++){
    int i=(starti+ii)%nc;
    int u=c[i];
    inpath[u]=1; for(int k=0;k<6;k++) cnt[nbr[u][k]]++;
    arr[hi++]=u;
    grow(depth+1);
    hi--; inpath[u]=0; for(int k=0;k<6;k++) cnt[nbr[u][k]]--;
    if(grownodes>growbudget) return;
  }
}

/* rebuild state from path stored in bar[blo..bhi-1] */
static void loadpath(int*a,int l,int h){
  memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
  lo=NV; hi=NV;
  for(int i=l;i<h;i++){
    int u=a[i];
    inpath[u]=1;
    for(int k=0;k<6;k++) cnt[nbr[u][k]]++;
  }
  /* copy into middle region */
  int n=h-l;
  for(int i=0;i<n;i++) arr[lo+i]=a[l+i];
  hi=lo+n;
}

static int cur[CAP]; static int curlo,curhi;

int main(int argc,char**argv){
  long long totalnodes=atoll(argv[1]);
  growbudget=atoll(argv[2]);
  int K=atoi(argv[3]);
  prand=atof(argv[4]);
  wdir=atoi(argv[5]);
  unsigned seed=argc>6?(unsigned)atoi(argv[6]):999;
  srand(seed);
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nbr[v][k++]=vid((x+1)%NX,y,z); nbr[v][k++]=vid((x+NX-1)%NX,y,z);
    nbr[v][k++]=vid(x,(y+1)%NY,z); nbr[v][k++]=vid(x,(y+NY-1)%NY,z);
    nbr[v][k++]=vid(x,y,(z+1)%NZ); nbr[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
  {FILE*f=fopen("/work/best.txt","r"); if(f){int n=0,ch; while((ch=fgetc(f))!=EOF) if(ch=='\n') n++; fclose(f); bestglobal=n;}}
  /* initial: random greedy descent from (0,0,0) */
  int s=vid(0,0,0);
  memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
  inpath[s]=1; for(int k=0;k<6;k++)cnt[nbr[s][k]]++;
  lo=NV; hi=NV; arr[hi++]=s;
  growbudget=atoll(getenv("INITB")?getenv("INITB"):"3000000"); grownodes=0;
  blo=bhi=0;
  grow(1);
  /* now bar[blo..bhi-1] is the best path found; set state to it */
  int n=bhi-blo; memcpy(cur,bar+blo,sizeof(int)*n); curlo=0; curhi=n;
  loadpath(cur,0,n);
  {FILE*f=fopen("/work/best.txt","r"); if(f){int a,b,c2,m=0; static int tmp[CAP]; while(fscanf(f,"%d %d %d",&a,&b,&c2)==3&&m<CAP) tmp[m++]=vid(a,b,c2); fclose(f); if(m>n){loadpath(tmp,0,m); n=m;}}}
  growbudget=atoll(argv[2]); grownodes=0;
  long long iters=0, impr=0;
  while(nodes<totalnodes){
    iters++;
    int d=hi-lo;
    /* save current */
    n=hi-lo; memcpy(cur,arr+lo,sizeof(int)*n);
    if(rand()%2){int i=lo,j=hi-1;while(i<j){int t=arr[i];arr[i]=arr[j];arr[j]=t;i++;j--;}}
    int k=1+rand()%K; if(k>d-2) k=d-2; if(k<1) k=1;
    int newhi=hi-k;
    /* remove k from back */
    for(int i=hi-1;i>=newhi;i--){int u=arr[i]; inpath[u]=0; for(int j=0;j<6;j++)cnt[nbr[u][j]]--;}
    hi=newhi;
    blo=lo; bhi=hi; memcpy(bar+lo,arr+lo,sizeof(int)*(hi-lo));
    grownodes=0;
    grow(hi-lo);
    if(bhi-blo>d){impr++;}
    /* adopt bar (best in this grow), whether improved or not; occasionally full restart */
    if(bhi-blo>=d || (rand()%100)<15 || (rand()%100)<8){
      n=bhi-blo; memcpy(cur,bar+blo,sizeof(int)*n);
      loadpath(cur,0,n);
    } else {
      loadpath(cur,0,d);
    }
    if((rand()%2000)==0){ /* full restart from scratch: random walk */
      memset(inpath,0,sizeof(inpath)); memset(cnt,0,sizeof(cnt));
      inpath[s]=1; for(int k2=0;k2<6;k2++)cnt[nbr[s][k2]]++;
      lo=NV;hi=NV;arr[hi++]=s;
      grownodes=0; blo=lo;bhi=hi;
      grow(1);
      n=bhi-blo; memcpy(cur,bar+blo,sizeof(int)*n); loadpath(cur,0,n);
    }
  }
  fprintf(stderr,"nodes=%lld iters=%lld impr=%lld best=%d\n",nodes,iters,impr,bestglobal);
  printf("%d\n",bestglobal);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static int inpath[N], bc[N], path[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }
static int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static void build(void){int x,y,z;for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){int v=vid(x,y,z),c=0;
 adj[v][c++]=vid((x+1)%NX,y,z);adj[v][c++]=vid((x+NX-1)%NX,y,z);
 adj[v][c++]=vid(x,(y+1)%NY,z);adj[v][c++]=vid(x,(y+NY-1)%NY,z);
 adj[v][c++]=vid(x,y,(z+1)%NZ);adj[v][c++]=vid(x,y,(z+NZ-1)%NZ);}}
static int bestlen, bestpath[N];
static int sim(int*pat,int p,int*fo,int start){
  int len=0,ptr=0,i,k;
  memset(inpath,0,sizeof(int)*N); memset(bc,0,sizeof(int)*N);
  int cur=start; inpath[cur]=1; for(i=0;i<6;i++) bc[adj[cur][i]]++;
  path[len++]=cur;
  for(;;){
    int took=-1;
    for(k=0;k<p;k++){ int d=pat[(ptr+k)%p]; int u=adj[cur][d]; if(!inpath[u]&&bc[u]==1){took=d;ptr=(ptr+k+1)%p;break;} }
    if(took<0){ for(k=0;k<6;k++){ int d=fo[k]; int u=adj[cur][d]; if(!inpath[u]&&bc[u]==1){took=d;break;} } }
    if(took<0) break;
    cur=adj[cur][took]; inpath[cur]=1; for(i=0;i<6;i++) bc[adj[cur][i]]++; path[len++]=cur;
  }
  return len;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):5.0; int seed=argc>2?atoi(argv[2]):1;
  rs^=(unsigned long long)seed*2654435761u;
  build(); bestlen=0;
  clock_t t0=clock(); long long it=0;
  int pat[16],fo[6],bestpat[16],bestp=0,bestfo[6];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    it++;
    int p=2+rnd()%11,i,j;
    for(i=0;i<p;i++) pat[i]=rnd()%6;
    for(i=0;i<6;i++) fo[i]=i;
    for(i=5;i>0;i--){ j=rnd()%(unsigned)(i+1); int t=fo[i];fo[i]=fo[j];fo[j]=t; }
    int l=sim(pat,p,fo,rnd()%N);
    if(l>bestlen){ bestlen=l; memcpy(bestpath,path,sizeof(int)*l); bestp=p; memcpy(bestpat,pat,sizeof(int)*p); memcpy(bestfo,fo,sizeof(int)*6);
      printf("len=%d p=%d pat:",l,p); for(i=0;i<p;i++)printf(" %d",bestpat[i]); printf(" fo:"); for(i=0;i<6;i++)printf(" %d",bestfo[i]); printf("\n");
      FILE*f=fopen("/work/patbest.txt","w"); for(i=0;i<l;i++){int v=bestpath[i],z=v%NZ,t=v/NZ,y=t%NY,x=t/NY; fprintf(f,"%d %d %d\n",x,y,z);} fclose(f);
    }
  }
  printf("final best=%d iters=%lld\n",bestlen,it);
  return 0;
}

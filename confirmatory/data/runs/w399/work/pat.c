#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define NX 7
#define NY 8
#define NZ 9
#define N (NX*NY*NZ)
static int adj[N][6];
static int inpath[N], bc[N];
static int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
static void build(void){int x,y,z;for(x=0;x<NX;x++)for(y=0;y<NY;y++)for(z=0;z<NZ;z++){int v=vid(x,y,z),c=0;
 adj[v][c++]=vid((x+1)%NX,y,z);adj[v][c++]=vid((x+NX-1)%NX,y,z);
 adj[v][c++]=vid(x,(y+1)%NY,z);adj[v][c++]=vid(x,(y+NY-1)%NY,z);
 adj[v][c++]=vid(x,y,(z+1)%NZ);adj[v][c++]=vid(x,y,(z+NZ-1)%NZ);}}
static int bestlen; static int bestpat[16], bestp;
/* follow pattern, return length before violation */
static int sim(int*pat,int p,int start){
  int len=0,cur=start,i;
  memset(inpath,0,sizeof(int)*N); memset(bc,0,sizeof(int)*N);
  inpath[cur]=1; for(i=0;i<6;i++) bc[adj[cur][i]]++;
  len=1;
  for(;;){
    int d=pat[(len-1)%p]; int nx=adj[cur][d];
    if(inpath[nx]||bc[nx]!=1) break;
    cur=nx; inpath[cur]=1; for(i=0;i<6;i++) bc[adj[cur][i]]++; len++;
  }
  return len;
}
int main(int argc,char**argv){
  int P=argc>1?atoi(argv[1]):8;
  build(); bestlen=0;
  int pat[16],p,i;
  for(p=1;p<=P;p++){
    long long total=1; for(i=0;i<p;i++) total*=6;
    long long code;
    for(code=0;code<total;code++){
      long long c=code; for(i=0;i<p;i++){pat[i]=c%6;c/=6;}
      int l=sim(pat,p,vid(0,0,0));
      if(l>bestlen){bestlen=l;bestp=p;memcpy(bestpat,pat,sizeof(int)*p);}
    }
  }
  printf("best=%d pat:",bestlen); for(i=0;i<bestp;i++)printf(" %d",bestpat[i]); printf("\n");
  return 0;
}

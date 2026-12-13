#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
int D[3]={NX,NY,NZ};
int nb[NV][6];
int seen[NV];
int pos[NV][3];
int pathv[NV];
static inline int vid(int x,int y,int z){return (x*NY+y)*NZ+z;}
void build(){
  for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
    int v=vid(x,y,z),k=0;
    nb[v][k++]=vid((x+1)%NX,y,z); nb[v][k++]=vid((x+NX-1)%NX,y,z);
    nb[v][k++]=vid(x,(y+1)%NY,z); nb[v][k++]=vid(x,(y+NY-1)%NY,z);
    nb[v][k++]=vid(x,y,(z+1)%NZ); nb[v][k++]=vid(x,y,(z+NZ-1)%NZ);
  }
}
/* steps encoded 0..5: 2*c+(s?1:0) where sign +1 if s==0 else -1 */
int evaluate(int*pat,int p,int*outlen,int*outpath){
  int x=0,y=0,z=0;
  memset(seen,0,sizeof(seen));
  int v=vid(0,0,0); seen[v]=1; pathv[0]=v; int len=1;
  for(int t=0;t<NV;t++){
    int s=pat[t%p]; int c=s>>1; int d=(s&1)?-1:1;
    int nx=x,ny=y,nz=z;
    if(c==0) nx=(x+d+NX)%NX; else if(c==1) ny=(y+d+NY)%NY; else nz=(z+d+NZ)%NZ;
    int w=vid(nx,ny,nz);
    if(seen[w]) { *outlen=len; return len; }
    for(int i=0;i<6;i++){int u=nb[w][i]; if(seen[u] && u!=v){ *outlen=len; return len; }}
    x=nx;y=ny;z=nz;v=w;seen[w]=1;pathv[len++]=w;
  }
  *outlen=len; return len;
}
int bp[16],blen=0,bpat[16],bperiod=0;
int main(){
  build();
  int outlen;
  for(int p=1;p<=7;p++){
    long long tot=1; for(int i=0;i<p;i++) tot*=6;
    for(long long code=0;code<tot;code++){
      int pat[16]; long long c=code;
      for(int i=0;i<p;i++){pat[i]=c%6;c/=6;}
      evaluate(pat,p,&outlen,NULL);
      if(outlen>blen){ blen=outlen; bperiod=p; for(int i=0;i<p;i++)bp[i]=pat[i];
        fprintf(stderr,"p=%d len=%d pat:",p,outlen); for(int i=0;i<p;i++)fprintf(stderr," %d",pat[i]); fprintf(stderr,"\n"); }
    }
  }
  fprintf(stderr,"BEST len=%d period=%d\n",blen,bperiod);
  /* write best path */
  evaluate(bp,bperiod,&outlen,NULL);
  FILE*f=fopen("/work/periodic.txt","w");
  for(int i=0;i<blen;i++){int v=pathv[i];fprintf(f,"%d %d %d\n",v/NY/NZ,(v/NZ)%NY,v%NZ);}
  fclose(f);
  return 0;
}

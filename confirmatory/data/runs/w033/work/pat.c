#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 504
static int nb[N][6];
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }
static int inpath[N];
static int path[N];

int main(int argc,char**argv){
    int nx=7,ny=8,nz=9;
    for(int x=0;x<nx;x++)for(int y=0;y<ny;y++)for(int z=0;z<nz;z++){
        int v=vid(x,y,z); int c=0;
        nb[v][c++]=vid((x+1)%nx,y,z);
        nb[v][c++]=vid((x+nx-1)%nx,y,z);
        nb[v][c++]=vid(x,(y+1)%ny,z);
        nb[v][c++]=vid(x,(y+ny-1)%ny,z);
        nb[v][c++]=vid(x,y,(z+1)%nz);
        nb[v][c++]=vid(x,y,(z+nz-1)%nz);
    }
    int L=(argc>1)?atoi(argv[1]):6;
    int maxpat=1; for(int i=0;i<L;i++) maxpat*=6;
    int best=0; char bestpat[16];
    for(int code=0;code<maxpat;code++){
        int pat[16]; int c2=code;
        for(int i=0;i<L;i++){ pat[i]=c2%6; c2/=6; }
        /* simulate from (0,0,0) */
        memset(inpath,0,sizeof(inpath));
        int v=vid(0,0,0); path[0]=v; inpath[v]=1; int len=1;
        for(int step=0; len<N; step++){
            int w=nb[v][pat[step%L]];
            if(inpath[w]) break;
            int good=1;
            for(int k=0;k<6;k++){ int u=nb[w][k]; if(u==v) continue; if(inpath[u]){good=0;break;} }
            if(!good) break;
            inpath[w]=1; path[len++]=w; v=w;
        }
        if(len>best){ best=len; for(int i=0;i<L;i++) bestpat[i]="xyzZYX"[pat[i]]; bestpat[L]=0;
            printf("L=%d best=%d pat=%s\n",L,best,bestpat); fflush(stdout); }
    }
    printf("FINAL L=%d best=%d pat=%s\n",L,best,bestpat);
    return 0;
}

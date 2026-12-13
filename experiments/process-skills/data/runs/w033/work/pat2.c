#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 504
static int nb[N][6];
static inline int vid(int x,int y,int z){ return (x*8+y)*9+z; }
static char inpath[N];
static unsigned long long rs=0x243F6A8885A308D3ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd()%(unsigned long long)n); }
static double elapsed(){ return (double)clock()/CLOCKS_PER_SEC; }

static int eval(int*pat,int L,int *outpath){
    memset(inpath,0,sizeof(inpath));
    int v=vid(0,0,0);
    if(outpath) outpath[0]=v;
    inpath[v]=1; int len=1;
    for(int st=0;len<N;st++){
        int w=nb[v][pat[st%L]];
        if(inpath[w]) break;
        int good=1;
        for(int k=0;k<6;k++){ int u=nb[w][k]; if(u==v) continue; if(inpath[u]){good=0;break;} }
        if(!good) break;
        inpath[w]=1; if(outpath) outpath[len]=w; v=w; len++;
    }
    return len;
}
static int bestlen=0, bestpath[N], bestpat[64], bestL=0;
static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<bestlen;i++){int v=bestpath[i];fprintf(f,"%d %d %d\n",v/72,(v/9)%8,v%9);}
    fclose(f);
}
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
    double limit=(argc>1)?atof(argv[1]):5.0;
    if(argc>2) rs=strtoull(argv[2],0,10)*6364136223846793005ULL+1;
    double t0=elapsed();
    int pat[64],tmp[64],cur[64],pp[N];
    long long ev=0;
    int Ls[8]={6,8,10,12,16,20,24,32};
    while(elapsed()-t0<limit){
        int L=Ls[rndint(8)];
        for(int i=0;i<L;i++) cur[i]=rndint(6);
        int curlen=eval(cur,L,NULL); ev++;
        int tries=0;
        while(elapsed()-t0<limit && tries<20000){
            memcpy(tmp,cur,L*sizeof(int));
            int nm=1+rndint(L<8?1:3);
            for(int q=0;q<nm;q++) tmp[rndint(L)]=rndint(6);
            int nl=eval(tmp,L,NULL); ev++;
            if(nl>=curlen){ memcpy(cur,tmp,L*sizeof(int)); curlen=nl; tries=0; if(nl>bestlen){ bestlen=eval(cur,L,bestpath); memcpy(bestpat,cur,L*sizeof(int)); bestL=L; save("patbest.txt"); printf("L=%d len=%d ev=%lld\n",L,bestlen,ev); fflush(stdout);} }
            else tries++;
        }
    }
    printf("FINAL bestlen=%d L=%d ev=%lld\n",bestlen,bestL,ev);
    return 0;
}

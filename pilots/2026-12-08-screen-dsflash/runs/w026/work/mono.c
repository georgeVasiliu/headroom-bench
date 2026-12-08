#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
static int nbr[NV][6], nbc[NV];
static int pos[NV];
static int px[NV], py[NV], pz[NV];
static int bp[NV]; static int blen=0;
static unsigned long long rngs;
static inline unsigned rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return (unsigned)rngs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void saveto(const char*fn,int*arr,int n){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<n;i++){ int z=arr[i]%NZ,y=(arr[i]/NZ)%NY,x=arr[i]/(NZ*NY); fprintf(f,"%d %d %d\n",x,y,z);} 
    fclose(f);
}

/* candidate validity: nv not visited, no chord */
static int okstep(int nv,int t){
    if(pos[nv]>=0) return 0;
    for(int k=0;k<6;k++){ int u=nbr[nv][k]; if(pos[u]>=0 && pos[u]!=t-1) return 0; }
    return 1;
}

int main(int argc,char**argv){
    double secs = argc>1?atof(argv[1]):10.0;
    rngs = argc>2?strtoull(argv[2],0,10):999ULL;
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z),c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
        nbc[v]=c;
    }
    clock_t t0=clock();
    long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        for(int i=0;i<NV;i++) pos[i]=-1;
        int x=0,y=0,z=0;
        int s=vid(0,0,0); pos[s]=0;
        px[0]=0;py[0]=0;pz[0]=0;
        int len=1;
        for(int t=1;;t++){
            int cn=0, ca[3], cvx[3],cvy[3],cvz[3],cvi[3];
            int nxv=(x+1)%NX, nyv=(y+1)%NY, nzv=(z+1)%NZ;
            int w;
            w=vid(nxv,y%NY,z%NZ); if(okstep(w,t)){ca[cn]=0;cvx[cn]=x+1;cvy[cn]=y;cvz[cn]=z;cvi[cn]=w;cn++;}
            w=vid(x%NX,nyv,z%NZ); if(okstep(w,t)){ca[cn]=1;cvx[cn]=x;cvy[cn]=y+1;cvz[cn]=z;cvi[cn]=w;cn++;}
            w=vid(x%NX,y%NY,nzv); if(okstep(w,t)){ca[cn]=2;cvx[cn]=x;cvy[cn]=y;cvz[cn]=z+1;cvi[cn]=w;cn++;}
            if(cn==0) break;
            int c = (cn==1)?0:rnd()%cn;
            x=cvx[c];y=cvy[c];z=cvz[c];
            pos[cvi[c]]=t;
            px[t]=x;py[t]=y;pz[t]=z;
            len++;
        }
        iters++;
        if(len>blen){ blen=len; for(int i=0;i<len;i++) bp[i]=vid(px[i]%NX,py[i]%NY,pz[i]%NZ); saveto("best.txt",bp,blen); }
    }
    printf("best %d iters %ld\n",blen,iters);
    return 0;
}

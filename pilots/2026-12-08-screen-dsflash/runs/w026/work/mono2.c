#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
static int nbr[NV][6];
static int pos[NV];
static int px[NV],py[NV],pz[NV];
static int best[NV]; static int blen=0;
static long nodes,budget;
static unsigned long long rngs;
static inline unsigned rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return (unsigned)rngs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static void savebest(int len){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<len;i++) fprintf(f,"%d %d %d\n",px[i]%NX,py[i]%NY,pz[i]%NZ);
    fclose(f); blen=len; memcpy(best,px,0);
}
static inline int okstep(int nv,int t){
    if(pos[nv]>=0) return 0;
    for(int k=0;k<6;k++){ int u=nbr[nv][k]; if(pos[u]>=0 && pos[u]!=t-1) return 0; }
    return 1;
}
static void dfs(int x,int y,int z,int t,int len){
    nodes++;
    if(len>blen){ savebest(len); }
    if(nodes>budget) return;
    /* candidates */
    int ci[3],cx[3],cy[3],cz[3],cw[3],cn=0;
    int w;
    w=vid((x+1)%NX,y%NY,z%NZ); if(okstep(w,t)){cw[cn]=w;cx[cn]=x+1;cy[cn]=y;cz[cn]=z;cn++;}
    w=vid(x%NX,(y+1)%NY,z%NZ); if(okstep(w,t)){cw[cn]=w;cx[cn]=x;cy[cn]=y+1;cz[cn]=z;cn++;}
    w=vid(x%NX,y%NY,(z+1)%NZ); if(okstep(w,t)){cw[cn]=w;cx[cn]=x;cy[cn]=y;cz[cn]=z+1;cn++;}
    if(!cn) return;
    /* order by phase balance: prefer smallest (x/7 etc) fraction -> i.e. prefer axis with min (lifted/dim) */
    double f[3];
    for(int i=0;i<cn;i++) f[i]=(double)cx[i]/NX+(double)cy[i]/NY+(double)cz[i]/NZ;
    for(int i=1;i<cn;i++){int a=cw[i],ax=cx[i],ay=cy[i],az=cz[i];double s=f[i];int j=i-1;
        while(j>=0&&f[j]>s){cw[j+1]=cw[j];cx[j+1]=cx[j];cy[j+1]=cy[j];cz[j+1]=cz[j];f[j+1]=f[j];j--;}
        cw[j+1]=a;cx[j+1]=ax;cy[j+1]=ay;cz[j+1]=az;f[j+1]=s;}
    if(cn>1 && (rnd()%100)<25){ int i=rnd()%cn; int a=cw[0];cw[0]=cw[i];cw[i]=a;
        a=cx[0];cx[0]=cx[i];cx[i]=a; a=cy[0];cy[0]=cy[i];cy[i]=a; a=cz[0];cz[0]=cz[i];cz[i]=a; }
    for(int i=0;i<cn;i++){
        pos[cw[i]]=t; px[t]=cx[i];py[t]=cy[i];pz[t]=cz[i];
        dfs(cx[i],cy[i],cz[i],t+1,len+1);
        pos[cw[i]]=-1;
        if(nodes>budget) return;
    }
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):10.0;
    rngs=argc>2?strtoull(argv[2],0,10):12345ULL;
    budget=argc>3?atol(argv[3]):200000;
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z),c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    clock_t t0=clock(); long iters=0; blen=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        for(int i=0;i<NV;i++) pos[i]=-1;
        int sx=rnd()%NX, sy=rnd()%NY, sz=rnd()%NZ;
        /* lift to random offsets */
        px[0]=sx;py[0]=sy;pz[0]=sz;
        pos[vid(sx,sy,sz)]=0;
        nodes=0;
        dfs(sx,sy,sz,1,1);
        iters++;
    }
    printf("best %d iters %ld\n",blen,iters);
    return 0;
}

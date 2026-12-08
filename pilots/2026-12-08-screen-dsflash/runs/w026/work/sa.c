#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define NX 7
#define NY 8
#define NZ 9
#define NV (NX*NY*NZ)
static int nbr[NV][6];
static int d[NV+1];
static int tv[NV+1];
static int pt[NV];
static int V;
static int bestV=0; static int bd[NV+1];
static unsigned long long rngs;
static inline unsigned rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return (unsigned)rngs; }
static inline double rndd(void){ return (rnd()&0xFFFFFF)/16777216.0; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }

static void savebest(void){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<V;i++){int v=tv[i],z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f); bestV=V; memcpy(bd,d,V*sizeof(int));
}
/* recompute validity from time i (i>=1): tv[0..i-1] and pt valid */
static void recomputeFrom(int i){
    int t=i;
    while(t<NV){
        int prev=tv[t-1];
        int nv=nbr[prev][d[t-1]];
        if(pt[nv]>=0) break;
        int bad=0;
        for(int k=0;k<6;k++){ int u=nbr[nv][k]; if(pt[u]>=0 && u!=prev){ bad=1; break; } }
        if(bad) break;
        tv[t]=nv; pt[nv]=t; t++;
        if(t>bestV){ V=t; savebest(); }
    }
    V=t;
    if(t>bestV){ bestV=t; memcpy(bd,d,t*sizeof(int)); }
}
static int fullbuild(int len){
    for(int i=0;i<NV;i++) pt[i]=-1;
    tv[0]=vid(0,0,0); pt[tv[0]]=0;
    int t=1;
    for(;t<len && t<NV;t++){
        int prev=tv[t-1]; int nv=nbr[prev][d[t-1]];
        if(pt[nv]>=0) break;
        int bad=0;
        for(int k=0;k<6;k++){int u=nbr[nv][k]; if(pt[u]>=0&&u!=prev){bad=1;break;}}
        if(bad) break;
        tv[t]=nv; pt[nv]=t;
    }
    V=t; return t;
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):10.0;
    rngs=argc>2?strtoull(argv[2],0,10):12345ULL;
    double T=argc>3?atof(argv[3]):1.5;
    int seedFromFile=argc>4?atoi(argv[4]):1;
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z),c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    /* seed: either random dirs or from best.txt path */
    int seeded=0;
    if(seedFromFile){
        FILE*f=fopen("best.txt","r");
        if(f){
            int n=0,x,y,z;
            while(fscanf(f,"%d %d %d",&x,&y,&z)==3){ tv[n]=vid(x%NX,y%NY,z%NZ); n++; if(n>NV) break;}
            fclose(f);
            if(n>1){
                for(int i=0;i+1<n;i++){ int a=tv[i],b=tv[i+1]; for(int k=0;k<6;k++) if(nbr[a][k]==b){ d[i]=k; break; } }
                /* verify and fill V */
                int len=fullbuild(n);
                if(len<n){ fprintf(stderr,"seed failed len %d of %d\n",len,n); }
                else seeded=1;
            }
        }
    }
    if(!seeded){ for(int i=0;i<NV;i++) d[i]=rnd()%6; fullbuild(NV); }
    if(V>bestV){ bestV=V; memcpy(bd,d,V*sizeof(int)); }
    clock_t t0=clock(); long iters=0,acc=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        if(V>=NV) break;
        int lim=V;  /* times 0..V-1 valid; mutate d[i] for i in [0,V-1] */
        int i;
        int r=rnd()%100;
        if(r<75){ int K=40; if(V<=K) i=rnd()%lim; else i=lim-K+(rnd()%K); }
        else i=rnd()%lim;
        int old=d[i]; int nd=rnd()%6;
        if(nd==old){ continue; }
        /* save old tv/pt for times >i undo: simplest is to record old V and rebuild after rejecting */
        static int ott[NV+1]; static int opt2[NV];
        int oldVV=V;
        memcpy(ott,tv,(V+1)*sizeof(int));
        /* clear pt for times >=i+1 */
        for(int t=i+1;t<oldVV;t++) pt[tv[t]]=-1;
        d[i]=nd;
        recomputeFrom(i+1);
        iters++;
        if(V>=oldVV){ acc++; }
        else {
            double delta=(double)(oldVV-V);
            if(rndd() < exp(-delta/T)){ acc++; }
            else {
                /* reject: restore */
                d[i]=old;
                for(int t=i+1;t<V;t++) pt[tv[t]]=-1;
                memcpy(tv,ott,(oldVV+1)*sizeof(int));
                for(int t=i+1;t<oldVV;t++) pt[tv[t]]=t;
                V=oldVV;
            }
        }
    }
    printf("best %d iters %ld acc %ld\n",bestV,iters,acc);
    return 0;
}

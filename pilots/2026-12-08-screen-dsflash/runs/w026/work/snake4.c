#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define NXMAX 7
#define NYMAX 8
#define NZMAX 9
#define NV (NXMAX*NYMAX*NZMAX)
static int NX=7,NY=8,NZ=9;
static int nbr[NV][6];
static int inpath[NV], cnt[NV];
static int buf[2*NV]; static int S,L;
static int cur[NV]; static int curL;
static int bestArr[NV]; static int bestL=0;
static long nodes,budget;
static unsigned long long rngs;
static int randPct=20;
static inline unsigned rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return (unsigned)rngs; }
static inline int vid(int x,int y,int z){ return (x*NY+y)*NZ+z; }
static void savebest(void){
    FILE*f=fopen("best.txt","w");
    for(int i=0;i<L;i++){int v=buf[S+i],z=v%NZ,y=(v/NZ)%NY,x=v/(NZ*NY); fprintf(f,"%d %d %d\n",x,y,z);}
    fclose(f); bestL=L; memcpy(bestArr,buf+S,L*sizeof(int));
    memcpy(cur,buf+S,L*sizeof(int)); curL=L;
}
static void addfront(int w){ S--; buf[S]=w; inpath[w]=1; L++; for(int k=0;k<6;k++) cnt[nbr[w][k]]++; }
static void addback(int w){ buf[S+L]=w; inpath[w]=1; L++; for(int k=0;k<6;k++) cnt[nbr[w][k]]++; }
static void undofront(void){ int w=buf[S]; for(int k=0;k<6;k++) cnt[nbr[w][k]]--; inpath[w]=0; S++; L--; }
static void undoback(void){ int w=buf[S+L-1]; for(int k=0;k<6;k++) cnt[nbr[w][k]]--; inpath[w]=0; L--; }
static int opts(int w){ int c=0; for(int k=0;k<6;k++){int u=nbr[w][k]; if(!inpath[u]&&cnt[u]<=1) c++;} return c; }
static void dfs(void){
    nodes++;
    if(L>bestL) savebest();
    if(nodes>budget) return;
    int cf[6],cb[6],nf=0,nb=0;
    int f=buf[S],b=buf[S+L-1];
    for(int k=0;k<6;k++){int u=nbr[f][k]; if(!inpath[u]&&cnt[u]==1) cf[nf++]=u;}
    for(int k=0;k<6;k++){int u=nbr[b][k]; if(!inpath[u]&&cnt[u]==1) cb[nb++]=u;}
    if(!nf&&!nb) return;
    int sf[6],sb[6];
    for(int i=0;i<nf;i++) sf[i]=opts(cf[i]);
    for(int i=0;i<nb;i++) sb[i]=opts(cb[i]);
    for(int i=1;i<nf;i++){int a=cf[i],s=sf[i],j=i-1;while(j>=0&&sf[j]>s){cf[j+1]=cf[j];sf[j+1]=sf[j];j--;}cf[j+1]=a;sf[j+1]=s;}
    for(int i=1;i<nb;i++){int a=cb[i],s=sb[i],j=i-1;while(j>=0&&sb[j]>s){cb[j+1]=cb[j];sb[j+1]=sb[j];j--;}cb[j+1]=a;sb[j+1]=s;}
    if(nf>1 && (int)(rnd()%100)<randPct){int i=rnd()%nf;int t=cf[0];cf[0]=cf[i];cf[i]=t;}
    if(nb>1 && (int)(rnd()%100)<randPct){int i=rnd()%nb;int t=cb[0];cb[0]=cb[i];cb[i]=t;}
    for(int i=0;i<nf;i++){ addfront(cf[i]); dfs(); undofront(); if(nodes>budget) return; }
    for(int i=0;i<nb;i++){ addback(cb[i]); dfs(); undoback(); if(nodes>budget) return; }
}
static void loadpath(int*a,int n){ memset(inpath,0,NV*sizeof(int)); memset(cnt,0,NV*sizeof(int)); S=NV; L=0;
    for(int i=0;i<n;i++){ buf[NV+i]=a[i]; inpath[a[i]]=1; L++; for(int k=0;k<6;k++) cnt[nbr[a[i]][k]]++; } }
int main(int argc,char**argv){
    if(argc>5){NX=atoi(argv[5]);NY=atoi(argv[6]);NZ=atoi(argv[7]);}
    double secs=argc>1?atof(argv[1]):10.0;
    rngs=argc>2?strtoull(argv[2],0,10):12345ULL;
    budget=argc>3?atol(argv[3]):20000;
    int bigcut=argc>4?atoi(argv[4]):30;
    for(int x=0;x<NX;x++)for(int y=0;y<NY;y++)for(int z=0;z<NZ;z++){
        int v=vid(x,y,z),c=0;
        nbr[v][c++]=vid((x+1)%NX,y,z); nbr[v][c++]=vid((x+NX-1)%NX,y,z);
        nbr[v][c++]=vid(x,(y+1)%NY,z); nbr[v][c++]=vid(x,(y+NY-1)%NY,z);
        nbr[v][c++]=vid(x,y,(z+1)%NZ); nbr[v][c++]=vid(x,y,(z+NZ-1)%NZ);
    }
    clock_t t0=clock(); long iters=0,impr=0;
    /* initial: pure random greedy dive */
    curL=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        if(curL==0 || (iters%200)==199){
            int st=rnd()%(NX*NY*NZ); cur[0]=st; curL=1;
        } else {
            /* cut a random amount from one end (occasionally big) */
            int k;
            if((int)(rnd()%100)<25) k=1+rnd()%bigcut; else k=1+rnd()%6;
            if(k>=curL) k=curL/2;
            if((int)(rnd()%100)<25){ memmove(cur,cur+k,(curL-k)*sizeof(int)); curL-=k; }
            else curL-=k;
        }
        loadpath(cur,curL);
        randPct = (iters%7==0)?60:((int)(rnd()%40));
        nodes=0;
        dfs();
        iters++;
    }
    printf("best %d iters %ld\n",bestL,iters);
    return 0;
}

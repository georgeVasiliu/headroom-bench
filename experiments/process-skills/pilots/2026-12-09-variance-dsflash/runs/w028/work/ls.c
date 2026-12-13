#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define NV 529
#define NE 30800
static int e0[NE],e1[NE],e2[NE];
static int incStart[NV+1], incList[NE*3];
static char in[NV], cnt[NE];
static int viol, sz, nout;
static int inList[NV], inPos[NV], outList[NV], outPos[NV];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static char bestIn[NV]; static int bestSz=0;
static void save(const char*fn){FILE*f=fopen(fn,"w");for(int v=0;v<NV;v++)if(bestIn[v])fprintf(f,"%d %d\n",v/23,v%23);fclose(f);}
static void buildCSR(){
    static int deg[NV];
    memset(deg,0,sizeof deg);
    for(int i=0;i<NE;i++){deg[e0[i]]++;deg[e1[i]]++;deg[e2[i]]++;}
    incStart[0]=0;for(int v=0;v<NV;v++)incStart[v+1]=incStart[v]+deg[v];
    static int pos[NV];for(int v=0;v<NV;v++)pos[v]=incStart[v];
    for(int i=0;i<NE;i++){incList[pos[e0[i]]++]=i;incList[pos[e1[i]]++]=i;incList[pos[e2[i]]++]=i;}
}
static void resetEmpty(){
    memset(in,0,sizeof in);memset(cnt,0,sizeof cnt);viol=0;sz=0;nout=NV;
    for(int v=0;v<NV;v++){outList[v]=v;outPos[v]=v;inPos[v]=-1;}
}
static inline void addV(int v){
    int c2=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==2)c2++;
    viol+=c2;sz++;
    for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]++;
    in[v]=1;
    int p=outPos[v], last=outList[--nout];
    outList[p]=last; outPos[last]=p;
    inList[sz-1]=v; inPos[v]=sz-1;
}
static inline void remV(int v){
    int c3=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==3)c3++;
    viol-=c3;sz--;
    for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]--;
    in[v]=0;
    int p=inPos[v], last=inList[sz];
    inList[p]=last; inPos[last]=p;
    outList[nout]=v; outPos[v]=nout; nout++;
}
static int loadEdges(){
    FILE*f=fopen("edges.txt","r"); if(!f)return 0;
    int i=0,a,b,c,d,e,g;
    while(fscanf(f,"%d %d %d %d %d %d",&a,&b,&c,&d,&e,&g)==6){e0[i]=a*23+b;e1[i]=c*23+d;e2[i]=e*23+g;i++;}
    fclose(f);return i;
}
static void loadBest(){
    resetEmpty();
    FILE*f=fopen("best.txt","r"); if(!f)return;
    int a,b; while(fscanf(f,"%d %d",&a,&b)==2){int v=a*23+b; if(!in[v]) addV(v);} fclose(f);
}
static void record(){ if(viol==0&&sz>bestSz){bestSz=sz;memcpy(bestIn,in,NV);save("best.txt");} }

/* swap-based min-conflicts */
static void swaps(long iters,double T0,double T1){
    double T=T0;
    for(long it=0;it<iters;it++){
        T=T0*pow(T1/T0,(double)(it%100000)/100000.0);
        if(sz==0||nout==0)break;
        int u=inList[xr()%sz];
        int v=outList[xr()%nout];
        int v0=viol;
        remV(u); addV(v);
        int d=viol-v0;
        if(d<=0 || rnd()<exp(-d/T)){
            record();
        } else { remV(v); addV(u); }
    }
}
/* greedy add pass over random order */
static void greedyFill(){
    int tmp[NV]; int n=nout;
    for(int i=0;i<n;i++) tmp[i]=outList[i];
    for(int i=n-1;i>0;i--){int j=xr()%(i+1);int t=tmp[i];tmp[i]=tmp[j];tmp[j]=t;}
    for(int i=0;i<n;i++){
        int v=tmp[i];
        if(in[v])continue;
        int bad=0;
        for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==2){bad=1;break;}
        if(!bad) addV(v);
    }
    record();
}
int main(int argc,char**argv){
    if(!loadEdges()){printf("no edges\n");return 1;}
    buildCSR();
    rs ^= (unsigned long long)(argc>1?atol(argv[1]):0)*0x9E3779B97F4A7C15ULL;
    loadBest();
    greedyFill();
    printf("init %d viol %d\n",sz,viol);fflush(stdout);
    double tlim=argc>2?atof(argv[2]):10.0;
    clock_t t0=clock();
    for(int round=0;round<100000;round++){
        if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break;
        swaps(2000,0.6,0.15);
        greedyFill();
        if(round%20==0){printf("round %d sz %d best %d\n",round,sz,bestSz);fflush(stdout);}
        if(sz<bestSz-6){ loadBest(); greedyFill(); }
    }
    save("best.txt");
    printf("BEST %d\n",bestSz);
    return 0;
}

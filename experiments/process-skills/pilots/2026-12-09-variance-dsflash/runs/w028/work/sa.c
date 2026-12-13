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
static int viol, sz;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static char bestIn[NV]; static int bestSz=0; static int bestViol=0;

static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int v=0;v<NV;v++) if(bestIn[v]) fprintf(f,"%d %d\n",v/23,v%23);
    fclose(f);
}
static int loadEdges(){
    FILE*f=fopen("edges.txt","r");
    if(!f)return 0;
    int i=0;int a,b,c,d,e,g;
    while(fscanf(f,"%d %d %d %d %d %d",&a,&b,&c,&d,&e,&g)==6){
        e0[i]=a*23+b;e1[i]=c*23+d;e2[i]=e*23+g;i++;
    }
    fclose(f);
    return i;
}
static void buildCSR(){
    static int deg[NV];
    memset(deg,0,sizeof deg);
    for(int i=0;i<NE;i++){deg[e0[i]]++;deg[e1[i]]++;deg[e2[i]]++;}
    incStart[0]=0;
    for(int v=0;v<NV;v++) incStart[v+1]=incStart[v]+deg[v];
    static int pos[NV];
    for(int v=0;v<NV;v++)pos[v]=incStart[v];
    for(int i=0;i<NE;i++){incList[pos[e0[i]]++]=i;incList[pos[e1[i]]++]=i;incList[pos[e2[i]]++]=i;}
}
static inline void addV(int v){
    int c2=0;
    for(int k=incStart[v];k<incStart[v+1];k++) if(cnt[incList[k]]==2)c2++;
    viol+=c2; sz++;
    for(int k=incStart[v];k<incStart[v+1];k++) cnt[incList[k]]++;
    in[v]=1;
}
static inline void remV(int v){
    int c3=0;
    for(int k=incStart[v];k<incStart[v+1];k++) if(cnt[incList[k]]==3)c3++;
    viol-=c3; sz--;
    for(int k=incStart[v];k<incStart[v+1];k++) cnt[incList[k]]--;
    in[v]=0;
}
static void clearAll(){
    memset(in,0,sizeof in);memset(cnt,0,sizeof cnt);viol=0;sz=0;
}
// SA run
static void run(double T0,double T1,double W,long iters,int seed){
    rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL+12345;
    for(long it=0;it<iters;it++){
        double frac=(double)it/iters;
        double T=T0*pow(T1/T0,frac);
        int v=xr()%NV;
        int dv; int dsz;
        if(in[v]){
            int c3=0;
            for(int k=incStart[v];k<incStart[v+1];k++) if(cnt[incList[k]]==3)c3++;
            dv=-c3; dsz=-1;
        } else {
            int c2=0;
            for(int k=incStart[v];k<incStart[v+1];k++) if(cnt[incList[k]]==2)c2++;
            dv=c2; dsz=1;
        }
        double dF = dsz - W*dv;
        if(dF>=0 || rnd()<exp(dF/T)){
            if(in[v]) remV(v); else addV(v);
            if(viol==0 && sz>bestSz){bestSz=sz;memcpy(bestIn,in,NV);save("best.txt");}
        }
    }
}
int main(int argc,char**argv){
    if(!loadEdges()){printf("no edges\n");return 1;}
    buildCSR();
    long total=argc>1?atol(argv[1]):5000000;
    int seed0=argc>2?atoi(argv[2]):0;
    // load existing best
    FILE*f=fopen("best.txt","r");
    if(f){int a,b;while(fscanf(f,"%d %d",&a,&b)==2){bestIn[a*23+b]=1;bestSz++;}fclose(f);}
    printf("start best %d\n",bestSz);fflush(stdout);
    double Ws[]={2.0,3.0,4.0,5.0,6.0,8.0};
    int nw=6;
    int runs=0;
    while(1){
        double W=Ws[runs%nw];
        clearAll();
        // random init: greedy random order
        int order[NV];for(int i=0;i<NV;i++)order[i]=i;
        for(int i=NV-1;i>0;i--){int j=xr()%(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
        // undo greedy: simpler restart with random half
        runs++;
        // Actually do: random subset init
        clearAll();
        for(int v=0;v<NV;v++) if(xr()%2) addV(v);
        run(3.0,0.05,W,total,seed0+runs*7919);
        printf("run %d W=%.1f best %d\n",runs,W,bestSz);fflush(stdout);
        if(runs>40)break;
    }
    save("best.txt");
    printf("BEST %d viol %d\n",bestSz,viol);
    return 0;
}

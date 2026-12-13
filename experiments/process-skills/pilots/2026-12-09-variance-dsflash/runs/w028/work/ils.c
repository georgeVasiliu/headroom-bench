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
static int loadEdges(){
    FILE*f=fopen("edges.txt","r"); if(!f)return 0;
    int i=0,a,b,c,d,e,g;
    while(fscanf(f,"%d %d %d %d %d %d",&a,&b,&c,&d,&e,&g)==6){e0[i]=a*23+b;e1[i]=c*23+d;e2[i]=e*23+g;i++;}
    fclose(f);return i;
}
static void buildCSR(){
    static int deg[NV]; memset(deg,0,sizeof deg);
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
static inline int conf2(int v){int c=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==2)c++;return c;}
static inline int conf3(int v){int c=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==3)c++;return c;}
static void record(){ if(viol==0&&sz>bestSz){bestSz=sz;memcpy(bestIn,in,NV);save("best.txt");} }
static void loadFile(const char*fn){
    resetEmpty(); FILE*f=fopen(fn,"r"); if(!f)return; int a,b;
    while(fscanf(f,"%d %d",&a,&b)==2){int v=a*23+b; if(!in[v])addV(v);} fclose(f);
}
static void repair(){
    int guard=0;
    while(viol>0&&guard++<10000){
        int v=inList[xr()%sz];
        int e=-1;
        for(int k=incStart[v];k<incStart[v+1];k++) if(cnt[incList[k]]==3){e=incList[k];break;}
        if(e<0)continue;
        int cand[3]={e0[e],e1[e],e2[e]};
        int bv=-1,bc=-1;
        for(int i=0;i<3;i++){int u=cand[i]; if(!in[u])continue; int c=conf3(u); if(c>bc){bc=c;bv=u;}}
        if(bv<0)break;
        remV(bv);
    }
}
static void greedyFill(){
    int tmp[NV];int n=nout;
    for(int i=0;i<n;i++)tmp[i]=outList[i];
    for(int i=n-1;i>0;i--){int j=xr()%(i+1);int t=tmp[i];tmp[i]=tmp[j];tmp[j]=t;}
    for(int i=0;i<n;i++){int v=tmp[i];if(in[v])continue;if(conf2(v)==0)addV(v);}
}
int main(int argc,char**argv){
    if(!loadEdges()){printf("no edges\n");return 1;}
    buildCSR();
    double tlim=argc>1?atof(argv[1]):10.0;
    rs^=(unsigned long long)(argc>2?atol(argv[2]):0)*0x9E3779B97F4A7C15ULL;
    { FILE*bf=fopen("best.txt","r"); int a,b; char tmpIn[NV]; memset(tmpIn,0,NV); int c=0;
      while(fscanf(bf,"%d %d",&a,&b)==2){tmpIn[a*23+b]=1;c++;} fclose(bf);
      bestSz=c; memcpy(bestIn,tmpIn,NV); }
    loadFile(argc>3?argv[3]:"best.txt");
    if(viol==0&&sz>bestSz){bestSz=sz;memcpy(bestIn,in,NV);}
    printf("start sz=%d viol=%d best=%d\n",sz,viol,bestSz);fflush(stdout);
    clock_t t0=clock();
    long iter=0;
    while(1){
        iter++;
        if((iter&15)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break;}
        int steps=1+xr()%3;
        for(int s=0;s<steps;s++){
            if(nout==0)break;
            /* pick candidate out vertex with min conf among sample */
            int bs=-1,bc=1<<30;
            int samples=8;
            for(int t=0;t<samples;t++){
                int v=outList[xr()%nout];
                int c=conf2(v);
                if(c<bc){bc=c;bs=v;if(c==0)break;}
            }
            if(bs<0)break;
            if(bc==0){addV(bs);}
            else{
                addV(bs); repair();
                if(viol>0)break;
            }
        }
        if(viol==0){
            greedyFill();
            record();
            if(sz<bestSz-3){ /* restore best from memory */
                resetEmpty();
                for(int v=0;v<NV;v++) if(bestIn[v]) addV(v);
            }
        }
    }
    if(viol==0)record();
    printf("BEST %d iter %ld\n",bestSz,iter);
    return 0;
}

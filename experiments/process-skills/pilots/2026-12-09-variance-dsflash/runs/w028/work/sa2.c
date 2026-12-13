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
static inline int conf2(int v){int c=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==2)c++;return c;}
static inline int conf3(int v){int c=0;for(int k=incStart[v];k<incStart[v+1];k++)if(cnt[incList[k]]==3)c++;return c;}
static inline void addV(int v){viol+=conf2(v);sz++;for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]++;in[v]=1;}
static inline void remV(int v){viol-=conf3(v);sz--;for(int k=incStart[v];k<incStart[v+1];k++)cnt[incList[k]]--;in[v]=0;}
static void clearAll(){memset(in,0,sizeof in);memset(cnt,0,sizeof cnt);viol=0;sz=0;}
static void loadBestInto(){clearAll();FILE*f=fopen("best.txt","r");if(!f)return;int a,b;while(fscanf(f,"%d %d",&a,&b)==2){int v=a*23+b;if(!in[v])addV(v);}fclose(f);}
static void record(){if(viol==0&&sz>bestSz){bestSz=sz;memcpy(bestIn,in,NV);save("best.txt");}}
int main(int argc,char**argv){
    if(!loadEdges()){printf("no edges\n");return 1;}
    buildCSR();
    double tlim=argc>1?atof(argv[1]):10.0;
    rs^=(unsigned long long)(argc>2?atol(argv[2]):0)*0x9E3779B97F4A7C15ULL;
    loadBestInto(); record();
    if(argc>3){ clearAll(); FILE*sf=fopen(argv[3],"r"); int a,b; while(fscanf(sf,"%d %d",&a,&b)==2){int v=a*23+b; if(!in[v])addV(v);} fclose(sf); printf("seed %d viol %d\n",sz,viol);}
    printf("start best %d\n",bestSz);fflush(stdout);
    clock_t t0=clock();
    long it=0;
    double W=3.0, T=0.35;
    double tstart=(double)t0;
    while(1){
        if((it&1023)==0){double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlim)break;}
        it++;
        int v=xr()%NV;
        int dv,dsz;
        if(in[v]){dv=-conf3(v);dsz=-1;}else{dv=conf2(v);dsz=1;}
        double dF=dsz-W*dv;
        if(dF>=0||rnd()<exp(dF/T)){
            if(in[v])remV(v);else addV(v);
            record();
        }
        if(viol==0)W*=0.999; else W*=1.001;
        if(W<1.5)W=1.5; if(W>40)W=40;
        // reheat occasionally from best
        if((it%2000000)==0){ loadBestInto(); T=0.35; }
    }
    save("best.txt");
    printf("BEST %d iters %ld\n",bestSz,it);
    return 0;
}

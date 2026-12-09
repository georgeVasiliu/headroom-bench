#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 23
#define NP (N*N)
#define MAXT 40000

static int tA[MAXT], tB[MAXT], tC[MAXT], T;
static int adjstart[NP+1], *adjlist;
static int cnt_[MAXT];
static int vlist[MAXT], vpos[MAXT], viol;
static int inS[NP];
static int bestS[NP], bestsz = -1;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int idx(int x,int y){ return x*N+y; }
static int sz;

static void build(void){
    T=0;
    for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++)
      for(int vx=-7;vx<=7;vx++)for(int vy=-7;vy<=7;vy++){
        if(vx==0&&vy==0) continue;
        int px=qx+3*vx, py=qy+3*vy;
        if(px<0||px>=N||py<0||py>=N) continue;
        tA[T]=idx(qx+vx,qy+vy); tB[T]=idx(qx,qy); tC[T]=idx(px,py); T++;
      }
    int *deg = calloc(NP,sizeof(int));
    for(int t=0;t<T;t++){ deg[tA[t]]++; deg[tB[t]]++; deg[tC[t]]++; }
    adjstart[0]=0;
    for(int i=0;i<NP;i++) adjstart[i+1]=adjstart[i]+deg[i];
    adjlist = malloc(sizeof(int)*adjstart[NP]);
    int *fill = calloc(NP,sizeof(int));
    for(int t=0;t<T;t++){
        adjlist[adjstart[tA[t]]+fill[tA[t]]++] = t;
        adjlist[adjstart[tB[t]]+fill[tB[t]]++] = t;
        adjlist[adjstart[tC[t]]+fill[tC[t]]++] = t;
    }
    free(deg); free(fill);
}

static void recompute(void){
    viol=0; sz=0;
    for(int t=0;t<T;t++) vpos[t]=-1;
    for(int t=0;t<T;t++){ cnt_[t]=inS[tA[t]]+inS[tB[t]]+inS[tC[t]];
        if(cnt_[t]==3){ vpos[t]=viol; vlist[viol++]=t; } }
    for(int i=0;i<NP;i++) sz+=inS[i];
}

static inline void setcnt(int t,int v){
    int old=cnt_[t];
    if(old==3 && v!=3){ int p=vpos[t], last=vlist[--viol]; vlist[p]=last; vpos[last]=p; vpos[t]=-1; }
    else if(old!=3 && v==3){ vpos[t]=viol; vlist[viol++]=t; }
    cnt_[t]=v;
}

static inline int deltaViol(int p){
    int dv=0;
    if(inS[p]){ for(int k=adjstart[p];k<adjstart[p+1];k++){ if(cnt_[adjlist[k]]==3) dv--; } }
    else { for(int k=adjstart[p];k<adjstart[p+1];k++){ if(cnt_[adjlist[k]]==2) dv++; } }
    return dv;
}

static inline void toggle(int p){
    int d = inS[p]? -1: 1;
    for(int k=adjstart[p];k<adjstart[p+1];k++){ int t=adjlist[k]; setcnt(t,cnt_[t]+d); }
    sz += d; inS[p] ^= 1;
}

static void saveBest(void){
    if(viol==0 && sz>bestsz){
        bestsz=sz; memcpy(bestS,inS,sizeof(inS));
        FILE*f=fopen("best.txt","w");
        for(int i=0;i<NP;i++) if(inS[i]) fprintf(f,"%d %d\n",i/N,i%N);
        fclose(f);
        fprintf(stderr,"  ** best %d\n",bestsz);
    }
}

static void greedyAdd(void){
    int order[NP]; for(int i=0;i<NP;i++) order[i]=i;
    for(int i=NP-1;i>0;i--){ int j=rndi(i+1); int tt=order[i];order[i]=order[j];order[j]=tt; }
    for(int i=0;i<NP;i++){ int p=order[i]; if(!inS[p] && deltaViol(p)==0) toggle(p); }
}

int main(int argc,char**argv){
    rs = argc>1? strtoull(argv[1],0,10) : 12345;
    if(!rs) rs=88172645463325252ULL;
    build();
    fprintf(stderr,"T=%d avdeg=%.1f\n",T,(double)adjstart[NP]/NP);
    double timelimit = argc>2? atof(argv[2]) : 20.0;
    double W = argc>3? atof(argv[3]) : 30.0;
    clock_t start = clock();
    long long iters=0;
    while(1){
        double el = (double)(clock()-start)/CLOCKS_PER_SEC;
        if(el>timelimit) break;
        for(int i=0;i<NP;i++) inS[i]=1;
        recompute();
        int steps = 2000000;
        double T0=1.5, T1=0.05;
        for(int it=0; it<steps; it++){
            double Temp = T0*pow(T1/T0, (double)it/steps);
            int p;
            if(viol>0 && rndd()<0.9){
                int t = vlist[rndi(viol)];
                int r = rndi(3);
                p = r==0? tA[t] : (r==1? tB[t] : tC[t]);
            } else p=rndi(NP);
            int dv = deltaViol(p);
            int dsz = inS[p]? -1: 1;
            double dE = W*dv - dsz;
            if(dE<=0 || rndd()<exp(-dE/Temp)) toggle(p);
            iters++;
            if(viol==0 && sz>bestsz){ greedyAdd(); saveBest(); }
        }
        fprintf(stderr,"iter %lld viol %d sz %d best %d el %.1f\n",iters,viol,sz,bestsz,el);
    }
    fprintf(stderr,"final best %d\n",bestsz);
    return 0;
}

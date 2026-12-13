#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 23
#define NP 529
#define MAXT 40000
#define MAXV 1100

static int NV, NT;
static int *TA,*TB,*TC;
static int Wt[MAXV];
static int adjstart[MAXV+1], *adjlist;
static int cnt_[MAXT];
static int vlist[MAXT], vpos[MAXT], viol;
static int inS[MAXV], sz, wsum;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int bestS[NP], bestsz=-1;

static void init_graph(int nv,int nt){
    NV=nv; NT=nt;
    TA=malloc(sizeof(int)*nt); TB=malloc(sizeof(int)*nt); TC=malloc(sizeof(int)*nt);
    int *deg=calloc(nv,sizeof(int));
    /* caller fills TA..TC after this: we need two-phase -> use separate build */
    free(deg);
}

/* build adjacency after TA/TB/TC are set */
static void build_adj(void){
    int *deg=calloc(NV,sizeof(int));
    for(int t=0;t<NT;t++){ deg[TA[t]]++; deg[TB[t]]++; deg[TC[t]]++; }
    adjstart[0]=0;
    for(int i=0;i<NV;i++) adjstart[i+1]=adjstart[i]+deg[i];
    adjlist=malloc(sizeof(int)*adjstart[NV]);
    int *fill=calloc(NV,sizeof(int));
    for(int t=0;t<NT;t++){
        adjlist[adjstart[TA[t]]+fill[TA[t]]++]=t;
        adjlist[adjstart[TB[t]]+fill[TB[t]]++]=t;
        adjlist[adjstart[TC[t]]+fill[TC[t]]++]=t;
    }
    free(deg); free(fill);
}

static void recompute(void){
    viol=0; sz=0; wsum=0;
    for(int t=0;t<NT;t++) vpos[t]=-1;
    for(int t=0;t<NT;t++){ cnt_[t]=inS[TA[t]]+inS[TB[t]]+inS[TC[t]];
        if(cnt_[t]==3){ vpos[t]=viol; vlist[viol++]=t; } }
    for(int i=0;i<NV;i++){ sz+=inS[i]; wsum+=inS[i]*Wt[i]; }
}

static inline void setcnt(int t,int v){
    int old=cnt_[t];
    if(old==3&&v!=3){ int p=vpos[t],last=vlist[--viol]; vlist[p]=last; vpos[last]=p; vpos[t]=-1; }
    else if(old!=3&&v==3){ vpos[t]=viol; vlist[viol++]=t; }
    cnt_[t]=v;
}

static inline int deltaViol(int p){
    int dv=0;
    if(inS[p]){ for(int k=adjstart[p];k<adjstart[p+1];k++){ if(cnt_[adjlist[k]]==3) dv--; } }
    else { for(int k=adjstart[p];k<adjstart[p+1];k++){ if(cnt_[adjlist[k]]==2) dv++; } }
    return dv;
}

static inline void toggle(int p){
    int d=inS[p]?-1:1;
    for(int k=adjstart[p];k<adjstart[p+1];k++){ int t=adjlist[k]; setcnt(t,cnt_[t]+d); }
    sz+=d; wsum+=d*Wt[p]; inS[p]^=1;
}

/* SA over graph maximizing wsum with viol=0.  E = Wv*viol - wsum */
static void sa(double steps,double T0,double T1,double Wv,int reset){
    if(reset){ for(int i=0;i<NV;i++) inS[i]=1; }
    recompute();
    for(int it=0;it<steps;it++){
        double Temp=T0*pow(T1/T0,(double)it/steps);
        int p;
        if(viol>0&&rndd()<0.92){
            int t=vlist[rndi(viol)];
            int r=rndi(3); p = r==0?TA[t]:(r==1?TB[t]:TC[t]);
        } else p=rndi(NV);
        int dv=deltaViol(p);
        int dw = inS[p]? -Wt[p] : Wt[p];
        double dE = Wv*dv - dw;
        if(dE<=0||rndd()<exp(-dE/Temp)) toggle(p);
    }
}

static void greedy_add(void){
    int order[MAXV]; for(int i=0;i<NV;i++) order[i]=i;
    for(int i=NV-1;i>0;i--){ int j=rndi(i+1); int t=order[i];order[i]=order[j];order[j]=t; }
    for(int i=0;i<NV;i++){ int p=order[i]; if(!inS[p]&&deltaViol(p)==0) toggle(p); }
}

static void saveBest2D(void){
    if(viol!=0) return;
    if(sz>bestsz){
        bestsz=sz;
        FILE*f=fopen("best.txt","w");
        for(int i=0;i<NP;i++) if(inS[i]) fprintf(f,"%d %d\n",i/N,i%N);
        fclose(f);
        fprintf(stderr,"  ** best %d (t=%.1f)\n",bestsz,(double)clock()/CLOCKS_PER_SEC);
    }
}

/* ---------- 2D graph ---------- */
static int T2A[MAXT],T2B[MAXT],T2C[MAXT];
static int t2adjstart[NP+1], *t2adj;

int main(int argc,char**argv){
    rs = argc>1?strtoull(argv[1],0,10):12345;
    if(!rs) rs=88172645463325252ULL;
    double tl = argc>2?atof(argv[2]):20.0;
    clock_t start=clock();

    /* --- build 2D triples --- */
    int n2=0;
    for(int qx=0;qx<N;qx++)for(int qy=0;qy<N;qy++)
      for(int vx=-7;vx<=7;vx++)for(int vy=-7;vy<=7;vy++){
        if(!vx&&!vy) continue;
        int px=qx+3*vx,py=qy+3*vy;
        if(px<0||px>=N||py<0||py>=N) continue;
        T2A[n2]=(qx+vx)*N+(qy+vy); T2B[n2]=qx*N+qy; T2C[n2]=px*N+py; n2++;
      }
    fprintf(stderr,"2D triples %d\n",n2);

    /* --- folding candidates --- */
    int ab[][2]={{1,8},{8,1},{1,9},{2,9},{1,10},{3,10},{2,11},{1,11},{3,11},{1,12}};
    int nab=sizeof(ab)/sizeof(ab[0]);
    int bestFold=-1;
    int foldS[NP];

    for(int ai=0;ai<nab;ai++){
        double el=(double)(clock()-start)/CLOCKS_PER_SEC;
        if(el>tl*0.55) break;
        int a=ab[ai][0],b=ab[ai][1];
        int Vmax=22*(a+b);
        int *vc=calloc(Vmax+1,sizeof(int));
        for(int y=0;y<N;y++)for(int x=0;x<N;x++) vc[a*x+b*y]++;
        /* 1D triples */
        int nt=0;
        static int lA[MAXT],lB[MAXT],lC[MAXT];
        for(int u=0;u<=Vmax;u++)for(int t=1;u+3*t<=Vmax;t++){
            lA[nt]=u; lB[nt]=u+t; lC[nt]=u+3*t; nt++;
            lA[nt]=u; lB[nt]=u+2*t; lC[nt]=u+3*t; nt++;
        }
        /* set up graph */
        NV=Vmax+1; NT=nt;
        TA=lA;TB=lB;TC=lC;
        for(int v=0;v<=Vmax;v++) Wt[v]=vc[v];
        build_adj();
        for(int seed=0;seed<3;seed++){
            sa(300000,1.5,0.02,12.0,1);
            greedy_add();
            if(viol==0&&wsum>bestFold){
                bestFold=wsum;
                memset(foldS,0,sizeof(foldS));
                for(int y=0;y<N;y++)for(int x=0;x<N;x++) if(inS[a*x+b*y]) foldS[x*N+y]=1;
            }
        }
        fprintf(stderr,"ab=(%d,%d) Vmax=%d best1D=%d totalbest=%d\n",a,b,Vmax,wsum,bestFold);
        free(adjlist); free(vc);
        /* free TA arrays: they are static lA -> nothing */
    }
    fprintf(stderr,"folding best %d\n",bestFold);

    /* --- 2D phase: seed from folding, run SA --- */
    NV=NP; NT=n2; TA=T2A;TB=T2B;TC=T2C;
    for(int i=0;i<NP;i++) Wt[i]=1;
    build_adj();

    int cur[NP]; memcpy(cur,foldS,sizeof(int)*NP);
    for(int i=0;i<NP;i++) inS[i]=cur[i];
    recompute(); greedy_add();
    if(viol==0){ saveBest2D(); memcpy(cur,inS,sizeof(inS)); }
    double W2 = argc>3?atof(argv[3]):4.0;
    while(1){
        double el=(double)(clock()-start)/CLOCKS_PER_SEC;
        if(el>tl) break;
        /* cycle: from current best, perturb and re-anneal */
        memcpy(inS,cur,sizeof(int)*NP);
        recompute();
        /* random removals */
        int k=20+rndi(40);
        for(int i=0;i<k;i++){ int p=rndi(NP); if(inS[p]) toggle(p); }
        for(int cyc=0;cyc<3;cyc++){
            sa(200000,1.0,0.03,W2,0);
            greedy_add();
            if(viol==0&&sz>bestsz){ saveBest2D(); memcpy(cur,inS,sizeof(inS)); }
            el=(double)(clock()-start)/CLOCKS_PER_SEC;
            if(el>tl) break;
        }
    }
    fprintf(stderr,"final best %d\n",bestsz);
    return 0;
}

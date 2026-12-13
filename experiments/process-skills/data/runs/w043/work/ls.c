#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 400

static int nP;
static int *pc;
static int **cp;
static int *cpn;

static int covered[NC];
static int owner[NC];
static int gpieces[MAXP];
static int ng;

/* local search state */
static int win[NC];       /* 1 if cell inside window */
static int lcov[NC];      /* local covered (1 = covered or blocked) */
static int cnt[NC];
static int lchosen[MAXP];
static int nl;
static int R;
static int bestLocal;
static int bestList[MAXP];
static long nodes;
static long nodeBudget;
static double tlimit;
static int timedOut;
static double t0;

static double now(void){ return (double)clock()/CLOCKS_PER_SEC - t0; }
static unsigned long rngs = 88172645463325252UL;
static unsigned long rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static double rndf(void){ return (rnd()>>11) * (1.0/9007199254740992.0); }

/* ---------- local DFS: maximize pieces inside window ---------- */
static void ldfs(int holesLeft){
    if(timedOut) return;
    if(++nodes > nodeBudget){ timedOut = 1; return; }
    int cell=-1, bv=1<<30;
    for(int i=0;i<NC;i++){
        if(lcov[i]) continue;
        if(cnt[i]<bv){ bv=cnt[i]; cell=i; if(bv==0) break; }
    }
    if(nl > bestLocal){ bestLocal = nl; memcpy(bestList,lchosen,nl*sizeof(int)); }
    if(cell<0) return;
    /* bound: nl + R/7 <= bestLocal  -> prune */
    if(nl + R/7 <= bestLocal) return;
    if(bv==0){
        if(holesLeft>0){
            /* hole this cell */
            lcov[cell]=1; R--;
            for(int j=0;j<cpn[cell];j++){
                int q=cp[cell][j];
                if(!win[pc[q*PS]]) continue; /* skip placements not fully in window */
                int *d=pc+q*PS;
                for(int k=0;k<PS;k++) cnt[d[k]]--;
            }
            ldfs(holesLeft-1);
            for(int j=0;j<cpn[cell];j++){
                int q=cp[cell][j];
                if(!win[pc[q*PS]]) continue;
                int *d=pc+q*PS;
                for(int k=0;k<PS;k++) cnt[d[k]]++;
            }
            R++; lcov[cell]=0;
        }
        return;
    }
    /* gather feasible */
    int list[64], ln=0;
    for(int j=0;j<cpn[cell];j++){
        int q=cp[cell][j];
        int *d=pc+q*PS;
        if(!win[d[0]]) continue;
        int ok=1;
        for(int k=0;k<PS;k++) if(lcov[d[k]]){ok=0;break;}
        if(ok) list[ln++]=q;
    }
    if(ln==0) return;
    for(int i=ln-1;i>0;i--){ int k=rnd()%(i+1); int t=list[i]; list[i]=list[k]; list[k]=t; }
    for(int i=0;i<ln;i++){
        int p=list[i]; int *d=pc+p*PS;
        for(int k=0;k<PS;k++) lcov[d[k]]=1;
        R -= PS;
        for(int k=0;k<PS;k++){
            int c=d[k];
            for(int j=0;j<cpn[c];j++){
                int q=cp[c][j];
                if(!win[pc[q*PS]]) continue;
                int *e=pc+q*PS;
                for(int m=0;m<PS;m++) cnt[e[m]]--;
            }
        }
        lchosen[nl++]=p;
        ldfs(holesLeft);
        nl--;
        for(int k=0;k<PS;k++){
            int c=d[k];
            for(int j=0;j<cpn[c];j++){
                int q=cp[c][j];
                if(!win[pc[q*PS]]) continue;
                int *e=pc+q*PS;
                for(int m=0;m<PS;m++) cnt[e[m]]++;
            }
        }
        R += PS;
        for(int k=0;k<PS;k++) lcov[d[k]]=0;
        if(timedOut) return;
    }
}

static int bestGlobal = -1;
static int bestG[MAXP];

static void saveBest(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=0;i<bestGlobal;i++){
        int p=bestG[i];
        for(int k=0;k<PS;k++) fprintf(f,"%d %d ", pc[p*PS+k]%N, pc[p*PS+k]/N);
        fprintf(f,"\n");
    }
    fclose(f);
    fprintf(stderr,"BEST %d  t=%.2f\n", bestGlobal, now());
}

static void setWindow(int x0,int y0,int w,int h){
    for(int i=0;i<NC;i++) win[i]=0;
    for(int y=y0;y<y0+h;y++) for(int x=x0;x<x0+w;x++) win[y*N+x]=1;
}

static void initCntLocal(void){
    for(int i=0;i<NC;i++) cnt[i]=0;
    for(int i=0;i<NC;i++){
        if(!win[i]) continue;
        int c=0;
        for(int j=0;j<cpn[i];j++){
            int q=cp[i][j]; int *d=pc+q*PS;
            if(!win[d[0]]) continue;
            int ok=1;
            for(int k=0;k<PS;k++) if(lcov[d[k]]){ok=0;break;}
            if(ok) c++;
        }
        cnt[i]=c;
    }
}

/* recompute lcov from global minus removed pieces */
static int initState(void){
    for(int i=0;i<NC;i++) lcov[i]=1;
    for(int i=0;i<NC;i++) if(win[i]) lcov[i]=0;
    /* remove pieces intersecting window */
    int keep[MAXP], nk=0, removed=0;
    for(int i=0;i<ng;i++){
        int p=gpieces[i]; int *d=pc+p*PS; int inter=0;
        for(int k=0;k<PS;k++) if(win[d[k]]){inter=1;break;}
        if(inter) removed++;
        else keep[nk++]=p;
    }
    ng=nk; memcpy(gpieces,keep,nk*sizeof(int));
    R=0;
    for(int i=0;i<NC;i++) if(win[i]) R++;
    nl=0; nodes=0; bestLocal=0; timedOut=0;
    initCntLocal();
    return removed;
}

int main(int argc,char**argv){
    double lim = argc>1?atof(argv[1]):30.0;
    tlimit = lim; t0 = (double)clock()/CLOCKS_PER_SEC;
    rngs = argc>2?(unsigned long)atol(argv[2])*2654435761UL+1:12345;
    long budget = argc>3?atol(argv[3]):30000;
    int wsize = argc>4?atoi(argv[4]):12;
    nodeBudget = budget;

    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][PS][2]; int no=0;
    int cur[PS][2], tmp[PS][2];
    for(int i=0;i<PS;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(cur));
        for(int m=0;m<2;m++){
            int s[PS][2];
            for(int i=0;i<PS;i++){s[i][0]=m?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}
            int mnx=99,mny=99;
            for(int i=0;i<PS;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
            for(int i=0;i<PS;i++){s[i][0]-=mnx;s[i][1]-=mny;}
            int dup=0;
            for(int o=0;o<no;o++){int same=1;
                for(int i=0;i<PS;i++){int f=0;for(int j=0;j<PS;j++) if(ori[o][j][0]==s[i][0]&&ori[o][j][1]==s[i][1]){f=1;break;} if(!f){same=0;break;}}
                if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<PS;i++){ori[no][i][0]=s[i][0];ori[no][i][1]=s[i][1];}no++;}
        }
    }
    int cap=30000;
    pc=malloc(sizeof(int)*cap*PS); nP=0;
    for(int o=0;o<no;o++){
        int mx=0,my=0;
        for(int i=0;i<PS;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
        for(int dy=0;dy+my<N;dy++)for(int dx=0;dx+mx<N;dx++){
            for(int i=0;i<PS;i++){int x=ori[o][i][0]+dx,y=ori[o][i][1]+dy;pc[nP*PS+i]=y*N+x;}
            nP++;
        }
    }
    cpn=calloc(NC,sizeof(int));
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++)cpn[pc[p*PS+i]]++;
    cp=malloc(sizeof(int*)*NC);
    int *fill=calloc(NC,sizeof(int));
    for(int c=0;c<NC;c++)cp[c]=malloc(sizeof(int)*cpn[c]);
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++){int c=pc[p*PS+i];cp[c][fill[c]++]=p;}
    fprintf(stderr,"nP=%d\n",nP);

    /* initial: whole board as one window, greedy-ish DFS with holes */
    for(int i=0;i<NC;i++) covered[i]=0;
    setWindow(0,0,N,N);
    ng=0;
    initState();
    /* allow many holes: budget = 4 + 7*5 */
    bestLocal=0; nodes=0; timedOut=0;
    nodeBudget = 2000000;
    ldfs(40);
    ng=bestLocal; memcpy(gpieces,bestList,ng*sizeof(int));
    fprintf(stderr,"initial %d (nodes %ld timeout %d)\n",ng,nodes,timedOut);
    bestGlobal=ng; memcpy(bestG,gpieces,ng*sizeof(int)); saveBest();

    /* local search */
    nodeBudget = budget;
    long iters=0;
    while(now() < tlimit){
        iters++;
        /* pick window */
        int w = wsize, h = wsize;
        if((rnd()&7)==0){ w += (int)(rnd()%5)-2; h += (int)(rnd()%5)-2; }
        if(w<6) w=6; if(h<6) h=6; if(w>N) w=N; if(h>N) h=N;
        int x0 = (int)(rnd()%(unsigned)(N-w+1));
        int y0 = (int)(rnd()%(unsigned)(N-h+1));
        setWindow(x0,y0,w,h);
        int removed = initState();
        ldfs(20);
        int got = bestLocal;
        int keepn = ng;
        /* after DFS, gpieces holds kept ones; append best list */
        memcpy(gpieces+keepn, bestList, got*sizeof(int));
        ng = keepn + got;
        int total = ng;
        if(total > bestGlobal){
            bestGlobal = total; memcpy(bestG,gpieces,total*sizeof(int)); saveBest();
        } else if(total < bestGlobal){
            /* accept only if it's a fresh start? reject: rebuild from bestG */
            /* accept sometimes to diversify */
            if(rndf() < 0.02){ /* keep worse */ }
            else { ng = bestGlobal; memcpy(gpieces,bestG,bestGlobal*sizeof(int)); }
        }
    }
    fprintf(stderr,"iters=%ld final=%d\n",iters,bestGlobal);
    return 0;
}

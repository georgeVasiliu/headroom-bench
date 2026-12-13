#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define W 47
#define NC (W*W)

static int P0[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

typedef struct { int c[7]; } Pl;
static Pl *pls; static int npl=0, plcap=200000;
static int (*plrow)[7];

/* ---------- placement generation with dedupe ---------- */
#define HSIZE (1<<19)
static int *htab; /* index+1 */

static unsigned hashcells(int *a){
    unsigned h=2166136261u;
    for(int i=0;i<7;i++){ h^=(unsigned)(a[i]+1); h*=16777619u; h^=h>>13; }
    return h;
}
static int samepl(int *a,int idx){
    for(int i=0;i<7;i++) if(a[i]!=pls[idx].c[i]) return 0;
    return 1;
}
static int addpl(int *a){
    /* a sorted */
    unsigned h=hashcells(a)&(HSIZE-1);
    while(htab[h]){
        int idx=htab[h]-1;
        if(samepl(a,idx)) return 0;
        h=(h+1)&(HSIZE-1);
    }
    if(npl>=plcap){ plcap*=2; pls=realloc(pls,plcap*sizeof(Pl)); }
    memcpy(pls[npl].c,a,7*sizeof(int));
    htab[h]=npl+1;
    npl++;
    return 1;
}

static int cmpint(const void*a,const void*b){return (*(int*)a)-(*(int*)b);}

/* ---------- DLX ---------- */
static int *L,*R,*U,*D,*C,*rowid;
static int *sz;
static int nnodes, nodecap;
static int budget0;
static int bestcount;
static int chosen[400]; static int nchosen;
static int bestrows[400];
static int solved=0;
static long long nodes_visited=0;
static long long node_limit=0;
static clock_t t0;
static double time_limit=0;
static int timeup=0;

static int newnode(){
    if(nnodes>=nodecap){ nodecap*=2; L=realloc(L,nodecap*sizeof(int)); R=realloc(R,nodecap*sizeof(int)); U=realloc(U,nodecap*sizeof(int)); D=realloc(D,nodecap*sizeof(int)); C=realloc(C,nodecap*sizeof(int)); rowid=realloc(rowid,nodecap*sizeof(int)); }
    return nnodes++;
}

static void cover(int c){
    R[L[c]]=R[c]; L[R[c]]=L[c];
    for(int i=D[c];i!=c;i=D[i])
        for(int j=R[i];j!=i;j=R[j]){
            D[U[j]]=D[j]; U[D[j]]=U[j]; sz[C[j]]--;
        }
}
static void uncover(int c){
    for(int i=U[c];i!=c;i=U[i])
        for(int j=L[i];j!=i;j=L[j]){
            sz[C[j]]++; D[U[j]]=j; U[D[j]]=j;
        }
    R[L[c]]=c; L[R[c]]=c;
}

static void save_solution(){
    for(int i=0;i<nchosen;i++) bestrows[i]=chosen[i];
    bestcount=nchosen;
    solved=1;
}

static void search(int budget){
    if(solved) return;
    nodes_visited++;
    if((nodes_visited & 0xFFFF)==0){
        if(node_limit && nodes_visited>node_limit) { timeup=1; }
        if(time_limit>0 && ((double)(clock()-t0)/CLOCKS_PER_SEC)>time_limit){ timeup=1; }
        if(timeup) return;
    }
    /* greedily skip zero-size columns */
    int skipped=0; int saved[2209]; int ns=0;
    for(int c=R[0];c!=0;c=R[c]){
        if(sz[c]==0){ saved[ns++]=c; }
    }
    if(ns>budget) return; /* cannot, but do not unlink yet */
    /* unlink them */
    for(int i=0;i<ns;i++){ int c=saved[i]; R[L[c]]=R[c]; L[R[c]]=L[c]; }
    /* prune: active columns count */
    int active=0;
    for(int c=R[0];c!=0;c=R[c]) active++;
    int rembudget=budget-ns;
    int need=active%7;
    if(need>rembudget){
        /* relink */
        for(int i=ns-1;i>=0;i--){ int c=saved[i]; R[L[c]]=c; L[R[c]]=c; }
        return;
    }
    if(active==0){
        save_solution();
        for(int i=ns-1;i>=0;i--){ int c=saved[i]; R[L[c]]=c; L[R[c]]=c; }
        return;
    }
    if(nchosen + active/7 <= bestcount){
        for(int i=ns-1;i>=0;i--){ int c=saved[i]; R[L[c]]=c; L[R[c]]=c; }
        return;
    }
    /* choose min column */
    int bestc=-1, bestsz=1<<30;
    for(int c=R[0];c!=0;c=R[c]){
        if(sz[c]<bestsz){ bestsz=sz[c]; bestc=c; if(bestsz<=1) break; }
    }
    int c=bestc;
    /* branch on rows of c */
    for(int r=D[c];r!=c;r=D[r]){
        int rid=rowid[r];
        /* cover all columns of this row */
        int cov[7]; int nc=0;
        for(int j=r;j!=r || nc==0;){
            /* iterate row nodes: start at r, then R until back to r */
            break;
        }
        /* simpler: use C[] and row links */
        int j=r;
        do { cover(C[j]); cov[nc++]=C[j]; j=R[j]; } while(j!=r);
        chosen[nchosen++]=rid;
        search(rembudget);
        nchosen--;
        for(int k=nc-1;k>=0;k--) uncover(cov[k]);
        if(solved||timeup) break;
    }
    for(int i=ns-1;i>=0;i--){ int c2=saved[i]; R[L[c2]]=c2; L[R[c2]]=c2; }
}

int main(int argc,char**argv){
    budget0 = argc>1?atoi(argv[1]):4;
    if(argc>2) node_limit=atoll(argv[2]);
    if(argc>3) time_limit=atof(argv[3]);
    int seed = argc>4?atoi(argv[4]):12345;
    srand(seed);
    t0=clock();
    pls=malloc(200000*sizeof(Pl));
    htab=calloc(HSIZE,sizeof(int));
    /* generate orientations */
    int cur[7][2], tmp[7][2];
    memcpy(cur,P0,sizeof(P0));
    for(int rot=0;rot<4;rot++){
        for(int refl=0;refl<2;refl++){
            int s[7][2];
            for(int i=0;i<7;i++){
                int x=cur[i][0], y=cur[i][1];
                if(refl) x=-x;
                s[i][0]=x; s[i][1]=y;
            }
            int mnx=100,mny=100;
            for(int i=0;i<7;i++){ if(s[i][0]<mnx)mnx=s[i][0]; if(s[i][1]<mny)mny=s[i][1]; }
            int w=0,h=0;
            for(int i=0;i<7;i++){ s[i][0]-=mnx; s[i][1]-=mny; if(s[i][0]>w)w=s[i][0]; if(s[i][1]>h)h=s[i][1]; }
            for(int dy=0;dy+h<W;dy++) for(int dx=0;dx+w<W;dx++){
                int a[7];
                for(int i=0;i<7;i++){ a[i]=(s[i][1]+dy)*W+(s[i][0]+dx); }
                qsort(a,7,sizeof(int),cmpint);
                addpl(a);
            }
        }
        /* rotate cur by 90: (x,y)->(y,-x) */
        for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
        memcpy(cur,tmp,sizeof(tmp));
    }
    fprintf(stderr,"placements: %d\n",npl);
    /* build DLX */
    nodecap = 1+NC+7*npl+10;
    L=malloc(nodecap*sizeof(int)); R=malloc(nodecap*sizeof(int));
    U=malloc(nodecap*sizeof(int)); D=malloc(nodecap*sizeof(int));
    C=malloc(nodecap*sizeof(int)); rowid=malloc(nodecap*sizeof(int));
    sz=malloc((NC+1)*sizeof(int));
    nnodes=0;
    int root=newnode();
    L[root]=root; R[root]=root;
    int prev=root;
    for(int c=1;c<=NC;c++){
        int id=newnode();
        L[id]=prev; R[prev]=id; prev=id;
        U[id]=id; D[id]=id; sz[id]=0; C[id]=id;
    }
    R[prev]=root; L[root]=prev;
    /* rows: shuffle order for randomization */
    int *order=malloc(npl*sizeof(int));
    for(int i=0;i<npl;i++) order[i]=i;
    for(int i=npl-1;i>0;i--){ int j=rand()%(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
    for(int oi=0;oi<npl;oi++){
        int p=order[oi];
        int first=-1,last=-1;
        for(int k=0;k<7;k++){
            int col=pls[p].c[k]+1;
            int id=newnode();
            C[id]=col; rowid[id]=p;
            /* insert at bottom of column col */
            U[id]=U[col]; D[id]=col; D[U[col]]=id; U[col]=id; sz[col]++;
            if(first<0){ first=id; L[id]=id; R[id]=id; last=id; }
            else { R[last]=id; L[id]=last; R[id]=first; L[first]=id; last=id; }
        }
    }
    bestcount=0;
    search(budget0);
    fprintf(stderr,"nodes=%lld solved=%d best=%d time=%.2f\n",nodes_visited,solved,bestcount,(double)(clock()-t0)/CLOCKS_PER_SEC);
    if(solved){
        FILE*f=fopen("best.txt","w");
        for(int i=0;i<bestcount;i++){
            int p=bestrows[i];
            for(int k=0;k<7;k++){
                int cell=pls[p].c[k];
                int x=cell%W,y=cell/W;
                fprintf(f,"%d %d ",x,y);
            }
            fprintf(f,"\n");
        }
        fclose(f);
    }
    return 0;
}

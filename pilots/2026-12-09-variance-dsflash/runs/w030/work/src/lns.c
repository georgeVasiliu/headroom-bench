#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NN (N*N)
#define PC 7

static int piece[PC][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int orient[8][PC][2]; static int norient;
static void norm7(int cs[PC][2]){int mx=100,my=100,i;for(i=0;i<PC;i++){if(cs[i][0]<mx)mx=cs[i][0];if(cs[i][1]<my)my=cs[i][1];}for(i=0;i<PC;i++){cs[i][0]-=mx;cs[i][1]-=my;}}
static int cmpc(const void*a,const void*b){const int*x=a,*y=b;if(x[0]!=y[0])return x[0]-y[0];return x[1]-y[1];}
static int same(int a[PC][2],int b[PC][2]){int i;for(i=0;i<PC;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void build_orients(void){int cur[PC][2],i,k,r,m;norient=0;for(i=0;i<PC;i++){cur[i][0]=piece[i][0];cur[i][1]=piece[i][1];}
 for(r=0;r<4;r++){for(m=0;m<2;m++){int t[PC][2];for(i=0;i<PC;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}norm7(t);qsort(t,PC,sizeof(t[0]),cmpc);int f=0;for(k=0;k<norient;k++)if(same(t,orient[k])){f=1;break;}if(!f){for(i=0;i<PC;i++){orient[norient][i][0]=t[i][0];orient[norient][i][1]=t[i][1];}norient++;}}
  int t2[PC][2];for(i=0;i<PC;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}for(i=0;i<PC;i++){cur[i][0]=t2[i][0];cur[i][1]=t2[i][1];}}}

static int plcells[20000*PC]; static int npl;
static int covstart[NN+1]; static int covlist[20000*PC];
static char occ[NN];
static int curlist[400], ncur;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(void){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}

static void build_all(void){
    int o,dx,dy,i;
    npl=0;
    for(o=0;o<norient;o++){
        int mx=0,my=0; for(i=0;i<PC;i++){if(orient[o][i][0]>mx)mx=orient[o][i][0];if(orient[o][i][1]>my)my=orient[o][i][1];}
        for(dy=0;dy+my<N;dy++)for(dx=0;dx+mx<N;dx++){
            for(i=0;i<PC;i++) plcells[npl*PC+i]=(orient[o][i][0]+dx)+(orient[o][i][1]+dy)*N;
            npl++;
        }
    }
    int cnt[NN]; memset(cnt,0,sizeof(cnt));
    for(i=0;i<npl*PC;i++) cnt[plcells[i]]++;
    covstart[0]=0; for(i=0;i<NN;i++) covstart[i+1]=covstart[i]+cnt[i];
    int *fill=malloc(sizeof(int)*NN); memcpy(fill,covstart,sizeof(int)*NN);
    for(int p=0;p<npl;p++) for(i=0;i<PC;i++) covlist[fill[plcells[p*PC+i]]++]=p;
    free(fill);
}

static int bestlist[400], nbest, bestcnt;

static void save_sol(const char*path){
    FILE*f=fopen(path,"w"); int i,j;
    for(i=0;i<ncur;i++){ for(j=0;j<PC;j++){ int c=plcells[curlist[i]*PC+j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
    fclose(f);
}

/* ---- window sub-solver ---- */
static int wx0,wy0,wx1,wy1;
static char inwin[NN];
static int winfree[NN]; static int nwinfree;
static int subOcc[NN];   /* 0 free,1 blocked(occupied outside or by placed in sub) */
static int subsel[400]; static int nsubsel;
static int subbest; static int subbestlist[400]; static int subbestn;
static long long subnodes, sublimit;

static void sub_dfs(int idx,int placed){
    if(subnodes++ > sublimit) return;
    while(idx<nwinfree && subOcc[winfree[idx]]) idx++;
    if(idx>=nwinfree){ if(placed>subbest){ subbest=placed; subbestn=nsubsel; memcpy(subbestlist,subsel,sizeof(int)*nsubsel);} return; }
    int rem=nwinfree-idx;
    if(placed + rem/PC <= subbest) return;
    int c=winfree[idx], i,j;
    for(i=covstart[c];i<covstart[c+1];i++){
        int p=covlist[i]; int ok=1;
        for(j=0;j<PC;j++){ int cc=plcells[p*PC+j]; if(!inwin[cc]||subOcc[cc]){ok=0;break;} }
        if(!ok) continue;
        for(j=0;j<PC;j++) subOcc[plcells[p*PC+j]]=1;
        subsel[nsubsel++]=p;
        sub_dfs(idx+1,placed+1);
        nsubsel--;
        for(j=0;j<PC;j++) subOcc[plcells[p*PC+j]]=0;
        if(subnodes>sublimit) return;
    }
    /* leave as hole */
    sub_dfs(idx+1,placed);
}

static int removedbuf[400]; static int nremoved;
static int solve_window(int x0,int y0,int x1,int y1,long long limit){
    wx0=x0;wy0=y0;wx1=x1;wy1=y1;
    memset(inwin,0,sizeof(inwin));
    int x,y;
    for(y=y0;y<=y1;y++) for(x=x0;x<=x1;x++) inwin[x+y*N]=1;
    memcpy(subOcc,occ,sizeof(occ));
    int i=0; nremoved=0;
    while(i<ncur){
        int p=curlist[i], j, hit=0;
        for(j=0;j<PC;j++) if(inwin[plcells[p*PC+j]]){hit=1;break;}
        if(hit){ removedbuf[nremoved++]=p; for(j=0;j<PC;j++) subOcc[plcells[p*PC+j]]=0; curlist[i]=curlist[--ncur]; }
        else i++;
    }
    nwinfree=0;
    for(y=y0;y<=y1;y++) for(x=x0;x<=x1;x++){ int c=x+y*N; if(!subOcc[c]) winfree[nwinfree++]=c; }
    subbest=0; subbestn=0; subnodes=0; sublimit=limit; nsubsel=0;
    sub_dfs(0,0);
    if(subbest>=nremoved){
        for(i=0;i<subbestn;i++){ int p=subbestlist[i],j; for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1; curlist[ncur++]=p; }
        return subbest-nremoved;
    } else {
        for(i=0;i<nremoved;i++){ int p=removedbuf[i],j; for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1; curlist[ncur++]=p; }
        return 0;
    }
}

static void init_greedy(void){
    int i; memset(occ,0,sizeof(occ)); ncur=0;
    int perm[20000]; for(i=0;i<npl;i++) perm[i]=i;
    for(i=npl-1;i>0;i--){int j=rnd(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    for(i=0;i<npl;i++){ int p=perm[i],j,ok=1; for(j=0;j<PC;j++) if(occ[plcells[p*PC+j]]){ok=0;break;} if(ok){ for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1; curlist[ncur++]=p; } }
}

int main(int argc,char**argv){
    build_orients(); build_all();
    if(argc>1) rngstate=strtoull(argv[1],0,10)*2654435761ULL+99991;
    double tlim = argc>2? atof(argv[2]) : 30.0;
    int winsz = argc>3? atoi(argv[3]) : 13;
    long long wlimit = argc>4? atoll(argv[4]) : 20000;
    clock_t t0=clock();
    init_greedy();
    fprintf(stderr,"init %d\n",ncur);
    bestcnt=ncur; save_sol("/work/solution.txt");
    long long it=0;
    while(1){
        it++;
        if((it&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        int w = winsz + rnd(3);
        int x0 = rnd(N-w), y0 = rnd(N-w);
        solve_window(x0,y0,x0+w-1,y0+w-1, wlimit);
        if(ncur>bestcnt){ bestcnt=ncur; save_sol("/work/solution.txt"); fprintf(stderr,"it %lld best %d\n",it,bestcnt); }
    }
    fprintf(stderr,"done best %d\n",bestcnt);
    save_sol("/work/solution.txt");
    return 0;
}

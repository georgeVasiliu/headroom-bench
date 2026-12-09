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
    int o,dx,dy,i; npl=0;
    for(o=0;o<norient;o++){
        int mx=0,my=0; for(i=0;i<PC;i++){if(orient[o][i][0]>mx)mx=orient[o][i][0];if(orient[o][i][1]>my)my=orient[o][i][1];}
        for(dy=0;dy+my<N;dy++)for(dx=0;dx+mx<N;dx++){
            for(i=0;i<PC;i++) plcells[npl*PC+i]=(orient[o][i][0]+dx)+(orient[o][i][1]+dy)*N;
            npl++; } }
    int cnt[NN]; memset(cnt,0,sizeof(cnt));
    for(i=0;i<npl*PC;i++) cnt[plcells[i]]++;
    covstart[0]=0; for(i=0;i<NN;i++) covstart[i+1]=covstart[i]+cnt[i];
    int *fill=malloc(sizeof(int)*NN); memcpy(fill,covstart,sizeof(int)*NN);
    for(int p=0;p<npl;p++) for(i=0;i<PC;i++) covlist[fill[plcells[p*PC+i]]++]=p;
    free(fill);
}
static void save_sol(const char*path){
    FILE*f=fopen(path,"w"); int i,j;
    for(i=0;i<ncur;i++){ for(j=0;j<PC;j++){ int c=plcells[curlist[i]*PC+j]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
    fclose(f);
}
static char inwin[NN]; static int winfree[NN]; static int nwinfree;
static char subOcc[NN];
static int subsel[400]; static int nsubsel;
static int subbest; static int subbestlist[400]; static int subbestn;
static long long subnodes, sublimit;
static void sub_dfs(int idx,int placed){
    if(subnodes++ > sublimit) return;
    while(idx<nwinfree && subOcc[winfree[idx]]) idx++;
    if(idx>=nwinfree){ if(placed>subbest){ subbest=placed; subbestn=nsubsel; memcpy(subbestlist,subsel,sizeof(int)*nsubsel);} return; }
    if(placed + (nwinfree-idx)/PC <= subbest) return;
    int c=winfree[idx], i,j;
    for(i=covstart[c];i<covstart[c+1];i++){
        int p=covlist[i],ok=1;
        for(j=0;j<PC;j++){ int cc=plcells[p*PC+j]; if(!inwin[cc]||subOcc[cc]){ok=0;break;} }
        if(!ok) continue;
        for(j=0;j<PC;j++) subOcc[plcells[p*PC+j]]=1;
        subsel[nsubsel++]=p;
        sub_dfs(idx+1,placed+1);
        nsubsel--;
        for(j=0;j<PC;j++) subOcc[plcells[p*PC+j]]=0;
        if(subnodes>sublimit) return;
    }
    sub_dfs(idx+1,placed);
}
static int removedbuf[400]; static int nremoved;
static int solve_window(int x0,int y0,int x1,int y1,long long limit){
    memset(inwin,0,sizeof(inwin)); int x,y;
    for(y=y0;y<=y1;y++) for(x=x0;x<=x1;x++) inwin[x+y*N]=1;
    memcpy(subOcc,occ,sizeof(occ));
    int i=0; nremoved=0;
    while(i<ncur){ int p=curlist[i],j,hit=0;
        for(j=0;j<PC;j++) if(inwin[plcells[p*PC+j]]){hit=1;break;}
        if(hit){ removedbuf[nremoved++]=p; for(j=0;j<PC;j++) subOcc[plcells[p*PC+j]]=0; curlist[i]=curlist[--ncur]; } else i++; }
    nwinfree=0;
    for(y=y0;y<=y1;y++) for(x=x0;x<=x1;x++){ int c=x+y*N; if(!subOcc[c]) winfree[nwinfree++]=c; }
    subbest=nremoved; subbestn=nremoved; memcpy(subbestlist,removedbuf,sizeof(int)*nremoved);
    subnodes=0; sublimit=limit; nsubsel=0;
    sub_dfs(0,0);
    if(subbest>=nremoved){
        for(i=0;i<subbestn;i++){ int p=subbestlist[i],j; for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1; curlist[ncur++]=p; }
        return subbest-nremoved;
    }
    for(i=0;i<nremoved;i++){ int p=removedbuf[i],j; for(j=0;j<PC;j++) occ[plcells[p*PC+j]]=1; curlist[ncur++]=p; }
    return 0;
}
static void load(const char*path){
    FILE*f=fopen(path,"r"); memset(occ,0,sizeof(occ)); ncur=0; int v[14];
    while(1){ int got=0; for(int k=0;k<7;k++){ if(fscanf(f,"%d",&v[2*k])!=1){got=1;break;} fscanf(f,"%d",&v[2*k+1]); }
        if(got)break;
        /* find matching placement */
        int cells[PC]; for(int k=0;k<PC;k++) cells[k]=v[2*k]+v[2*k+1]*N;
        /* normalize and search */
        int mnx=100,mny=100; for(int k=0;k<PC;k++){int x=cells[k]%N,y=cells[k]/N; if(x<mnx)mnx=x; if(y<mny)mny=y;}
        int found=-1;
        for(int p=0;p<npl&&found<0;p++){ /* quick check: placement's min corner */
            int px=100,py=100; for(int k=0;k<PC;k++){int x=plcells[p*PC+k]%N,y=plcells[p*PC+k]/N; if(x<px)px=x; if(y<py)py=y;}
            if(px!=mnx||py!=mny) continue;
            char tmp[NN]; memset(tmp,0,sizeof(tmp));
            for(int k=0;k<PC;k++) tmp[plcells[p*PC+k]]=1;
            int ok=1; for(int k=0;k<PC;k++) if(!tmp[cells[k]]){ok=0;break;}
            if(ok) found=p;
        }
        if(found<0){fprintf(stderr,"load fail\n");exit(1);}
        for(int k=0;k<PC;k++) occ[plcells[found*PC+k]]=1;
        curlist[ncur++]=found;
    }
    fclose(f);
}
int main(int argc,char**argv){
    build_orients(); build_all();
    rngstate=strtoull(argv[1],0,10)*2654435761ULL+99991;
    double tlim=atof(argv[2]);
    long long wlimit=atoll(argv[3]);
    if(argc>4) load(argv[4]); else { memset(occ,0,sizeof(occ)); ncur=0; }
    int bestcnt=ncur; clock_t t0=clock(); long long it=0;
    fprintf(stderr,"start %d\n",ncur);
    while(1){
        it++;
        if((it&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        int w,h,x0,y0;
        int r=rnd(100);
        if(r<45){ w=10+rnd(7); h=10+rnd(7); }
        else if(r<70){ w=6+rnd(5); h=18+rnd(12); }
        else if(r<95){ w=18+rnd(12); h=6+rnd(5); }
        else { w=N; h=5+rnd(4); }
        if(w>N)w=N; if(h>N)h=N;
        x0=rnd(N-w+1); y0=rnd(N-h+1);
        solve_window(x0,y0,x0+w-1,y0+h-1,wlimit);
        if(ncur>bestcnt){ bestcnt=ncur; save_sol("/work/solution.txt"); fprintf(stderr,"it %lld best %d (win %dx%d at %d,%d)\n",it,bestcnt,w,h,x0,y0); }
    }
    fprintf(stderr,"done best %d iters %lld\n",bestcnt,it);
    save_sol("/work/solution.txt");
    return 0;
}

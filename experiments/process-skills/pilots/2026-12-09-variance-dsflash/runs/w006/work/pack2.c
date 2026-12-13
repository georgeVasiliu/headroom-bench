#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 20000

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xr()%(unsigned long long)m);}

static int pcell[MAXPL][7];
static int np=0;
static int cellstart[NC+1];
static int *celllist;
static signed char blockcount[MAXPL];
static short counts[NC];
static char isfree[NC];
static int grid[NC];

static int piecepid[400];
static int piececell[400][7];
static int npieces=0;

static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static int shapes[8][7][2]; static int nshapes=0;

static void normshape(int s[7][2]){
    int mx=s[0][0],my=s[0][1];
    for(int i=1;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}
    for(int i=0;i<7;i++){s[i][0]-=mx;s[i][1]-=my;}
}
static void sortshape(int s[7][2]){
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
        if(s[j][0]<s[i][0]||(s[j][0]==s[i][0]&&s[j][1]<s[i][1])){int a=s[i][0],b=s[i][1];s[i][0]=s[j][0];s[i][1]=s[j][1];s[j][0]=a;s[j][1]=b;}
    }
}
static int eqshape(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
static void addshape(int s[7][2]){
    int t[7][2]; memcpy(t,s,sizeof(t)); normshape(t); sortshape(t);
    for(int i=0;i<nshapes;i++){int u[7][2];memcpy(u,shapes[i],sizeof(u));sortshape(u);if(eqshape(t,u))return;}
    memcpy(shapes[nshapes],t,sizeof(t)); nshapes++;
}
static void buildshapes(){
    int cur[7][2]; memcpy(cur,base,sizeof(cur));
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
        addshape(cur);
        int m[7][2]; for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}
        addshape(m);
    }
}
static void buildplacements(){
    np=0;
    for(int si=0;si<nshapes;si++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(shapes[si][i][0]>w)w=shapes[si][i][0];if(shapes[si][i][1]>h)h=shapes[si][i][1];}
        for(int dx=0;dx+w<N;dx++)for(int dy=0;dy+h<N;dy++){
            for(int i=0;i<7;i++) pcell[np][i]=(shapes[si][i][0]+dx)+(shapes[si][i][1]+dy)*N;
            np++;
        }
    }
    // CSR
    for(int c=0;c<=NC;c++) cellstart[c]=0;
    for(int p=0;p<np;p++)for(int i=0;i<7;i++) cellstart[pcell[p][i]+1]++;
    for(int c=0;c<NC;c++) cellstart[c+1]+=cellstart[c];
    celllist=malloc(sizeof(int)*cellstart[NC]);
    int *fill=malloc(sizeof(int)*NC);
    memcpy(fill,cellstart,sizeof(int)*NC);
    for(int p=0;p<np;p++)for(int i=0;i<7;i++) celllist[fill[pcell[p][i]]++]=p;
    free(fill);
}

static void st_reset(){
    for(int c=0;c<NC;c++){isfree[c]=1;grid[c]=-1;counts[c]=(short)(cellstart[c+1]-cellstart[c]);}
    memset(blockcount,0,np);
    npieces=0;
}
static void doplace(int p){
    for(int i=0;i<7;i++){int d=pcell[p][i];isfree[d]=0;grid[d]=npieces;}
    for(int i=0;i<7;i++){
        int d=pcell[p][i];
        for(int k=cellstart[d];k<cellstart[d+1];k++){
            int q=celllist[k];
            if(blockcount[q]==0){ for(int j=0;j<7;j++) counts[pcell[q][j]]--; }
            blockcount[q]++;
        }
    }
    piecepid[npieces]=p;
    for(int i=0;i<7;i++) piececell[npieces][i]=pcell[p][i];
    npieces++;
}
static void dounplace(int slot){
    int p=piecepid[slot];
    for(int i=0;i<7;i++){int d=pcell[p][i];isfree[d]=1;grid[d]=-1;}
    // swap-remove
    int last=npieces-1;
    if(slot!=last){
        piecepid[slot]=piecepid[last];
        for(int i=0;i<7;i++){piececell[slot][i]=piececell[last][i];grid[piececell[slot][i]]=slot;}
    }
    npieces--;
    for(int i=0;i<7;i++){
        int d=pcell[p][i];
        for(int k=cellstart[d];k<cellstart[d+1];k++){
            int q=celllist[k];
            blockcount[q]--;
            if(blockcount[q]==0){ for(int j=0;j<7;j++) counts[pcell[q][j]]++; }
        }
    }
}
// greedy fill: MRV with random tie-breaking
static void greedyfill(){
    while(1){
        int bestc=-1,bestv=1000000,cnt=0;
        for(int c=0;c<NC;c++){
            if(isfree[c]){
                int v=counts[c];
                if(v>0){
                    if(v<bestv){bestv=v;bestc=c;cnt=1;}
                    else if(v==bestv){cnt++; if(rnd(cnt)==0) bestc=c;}
                }
            }
        }
        if(bestc<0) return;
        // choose random valid placement covering bestc
        int chosen=-1,nv=0;
        for(int k=cellstart[bestc];k<cellstart[bestc+1];k++){
            int q=celllist[k];
            if(blockcount[q]==0){ nv++; if(rnd(nv)==0) chosen=q; }
        }
        if(chosen<0) return; // shouldn't happen
        doplace(chosen);
    }
}
static int nholes(){
    int h=0; for(int c=0;c<NC;c++) if(isfree[c]) h++;
    return h;
}

/* ---------------- exact sub-solver ---------------- */
static int sinS[NC];
static int scells[NC], sn;
static int scellidx[NC];
static int s_start[NC+1];
static int *s_list;
static int s_bc[MAXPL];
static int s_cnt[NC];
static char s_cov[NC];
static int s_cur;
static int s_stack[MAXPL]; static int s_stackn;
static int s_target;
static long s_nodes, s_nodelimit;
static int s_result[MAXPL]; static int s_resultn;

static int splstamp[MAXPL]; static int splstampv=0;

static void build_S(){
    sn=0;
    for(int c=0;c<NC;c++){ scellidx[c]=-1; }
    for(int c=0;c<NC;c++) if(sinS[c]){ scellidx[c]=sn; scells[sn++]=c; }
    // collect placements fully in S
    splstampv++;
    int cap=0;
    for(int i=0;i<sn;i++){
        int c=scells[i];
        for(int k=cellstart[c];k<cellstart[c+1];k++){
            int q=celllist[k];
            if(splstamp[q]==splstampv) continue;
            splstamp[q]=splstampv;
            int ok=1;
            for(int t=0;t<7;t++) if(!sinS[pcell[q][t]]){ok=0;break;}
            if(ok) cap++;
        }
    }
    // CSR
    for(int i=0;i<=sn;i++) s_start[i]=0;
    for(int i=0;i<sn;i++){
        int c=scells[i];
        for(int k=cellstart[c];k<cellstart[c+1];k++){
            int q=celllist[k];
            if(splstamp[q]!=splstampv) continue;
            splstamp[q]=-splstampv-1; // mark as counted
            int ok=1; for(int t=0;t<7;t++) if(!sinS[pcell[q][t]]){ok=0;break;}
            if(ok){ for(int t=0;t<7;t++) s_start[scellidx[pcell[q][t]]+1]++; }
        }
    }
    for(int i=0;i<sn;i++) s_start[i+1]+=s_start[i];
    s_list=malloc(sizeof(int)*s_start[sn]);
    int *fill=malloc(sizeof(int)*sn);
    memcpy(fill,s_start,sizeof(int)*sn);
    splstampv++;
    for(int i=0;i<sn;i++){
        int c=scells[i];
        for(int k=cellstart[c];k<cellstart[c+1];k++){
            int q=celllist[k];
            if(splstamp[q]==splstampv) continue;
            splstamp[q]=splstampv;
            int ok=1; for(int t=0;t<7;t++) if(!sinS[pcell[q][t]]){ok=0;break;}
            if(ok){ for(int t=0;t<7;t++) s_list[fill[scellidx[pcell[q][t]]]++]=q; }
        }
    }
    free(fill);
    for(int i=0;i<sn;i++){ s_cnt[i]=s_start[i+1]-s_start[i]; s_cov[i]=0; }
    memset(s_bc,0,sizeof(int)*np);
    s_cur=0; s_stackn=0;
}
static void splace(int q){
    for(int j=0;j<7;j++) s_cov[scellidx[pcell[q][j]]]=1;
    for(int j=0;j<7;j++){ int di=scellidx[pcell[q][j]];
        for(int k=s_start[di];k<s_start[di+1];k++){ int q2=s_list[k];
            if(s_bc[q2]==0){ for(int t=0;t<7;t++) s_cnt[scellidx[pcell[q2][t]]]--; }
            s_bc[q2]++;
        }
    }
    s_stack[s_stackn++]=q; s_cur++;
}
static void sunplace(int q){
    s_stackn--; s_cur--;
    for(int j=0;j<7;j++){ int di=scellidx[pcell[q][j]];
        for(int k=s_start[di];k<s_start[di+1];k++){ int q2=s_list[k];
            s_bc[q2]--;
            if(s_bc[q2]==0){ for(int t=0;t<7;t++) s_cnt[scellidx[pcell[q2][t]]]++; }
        }
    }
    for(int j=0;j<7;j++) s_cov[scellidx[pcell[q][j]]]=0;
}
static int sdfs(int freecnt){
    if(s_cur==s_target){ return 1; }
    if(++s_nodes>s_nodelimit) return -1;
    int need=s_target-s_cur;
    if(freecnt < 7*need) return 0;
    int bc=-1,bv=1000000;
    for(int i=0;i<sn;i++) if(!s_cov[i]){ int v=s_cnt[i]; if(v<bv){bv=v;bc=i; if(v==0)break;} }
    if(bc<0) return 0;
    if(bv>0){
        for(int k=s_start[bc];k<s_start[bc+1];k++){
            int q=s_list[k];
            if(s_bc[q]) continue;
            splace(q);
            int r=sdfs(freecnt-7);
            if(r!=0){ if(r==1){ return 1; } sunplace(q); return -1; }
            sunplace(q);
        }
    }
    if(freecnt-1 >= 7*need){
        s_cov[bc]=1;
        int r=sdfs(freecnt-1);
        s_cov[bc]=0;
        if(r!=0) return r;
    }
    return 0;
}
static int solvecount=0;
/* try to tile S with exactly target pieces; return 1 and fill s_result if success */
static int solve_region(int target,long nodelimit){
    s_target=target; s_nodes=0; s_nodelimit=nodelimit;
    solvecount++;
    build_S();
    int r=sdfs(sn);
    if(r==1){ s_resultn=s_stackn; memcpy(s_result,s_stack,sizeof(int)*s_stackn); }
    free(s_list);
    return r;
}

int bestn=0; static int bestpieces[400][7];
static void savebest(const char*path){
    FILE*f=fopen(path,"w");
    for(int k=0;k<bestn;k++){
        for(int i=0;i<7;i++) fprintf(f,"%d %d ",bestpieces[k][i]%N,bestpieces[k][i]/N);
        fprintf(f,"\n");
    }
    fclose(f);
}
static void record(){
    if(npieces>bestn){
        bestn=npieces;
        for(int k=0;k<npieces;k++) memcpy(bestpieces[k],piececell[k],sizeof(int)*7);
        savebest("/work/best.txt");
        printf("best %d holes %d\n",bestn,NC-7*bestn); fflush(stdout);
    }
}
int main(int argc,char**argv){
    double tlim = argc>1?atof(argv[1]):60.0;
    if(argc>2) rngstate=(unsigned long long)atoll(argv[2])*2654435761ULL+12345;
    int RAD = argc>3?atoi(argv[3]):5;
    long NL = argc>4?atol(argv[4]):200000;
    buildshapes(); buildplacements();
    fprintf(stderr,"shapes %d placements %d\n",nshapes,np);
    clock_t t0=clock();
    st_reset(); greedyfill(); record();
    // phase 1: quick ILS with greedy refill
    double ph1=tlim*0.35;
    int saved[400];
    while((double)(clock()-t0)/CLOCKS_PER_SEC < ph1){
        int cur=npieces;
        int nh=0; for(int c=0;c<NC;c++) if(isfree[c]) nh++;
        int cx,cy;
        if(nh>0 && rnd(10)<8){ int t=rnd(nh),h=-1; for(int c=0;c<NC;c++) if(isfree[c]){ if(t--==0){h=c;break;} } cx=h%N; cy=h/N; }
        else { cx=rnd(N); cy=rnd(N); }
        int R = 1+rnd(4);
        int x0=cx-R,y0=cy-R,x1=cx+R,y1=cy+R;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=N)x1=N-1; if(y1>=N)y1=N-1;
        int nsaved=0;
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
            int slot=grid[x+y*N];
            if(slot>=0){ saved[nsaved++]=piecepid[slot]; dounplace(slot); }
        }
        greedyfill();
        if(npieces<cur){
            while(npieces > cur-nsaved) dounplace(npieces-1);
            for(int i=0;i<nsaved;i++) doplace(saved[i]);
        }
        record();
    }
    fprintf(stderr,"phase1 best %d\n",bestn);
    // phase 2: exact LNS
    long its=0,succ=0,fail=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlim){
        its++;
        int cur=npieces;
        // pick a hole
        int nh=0; for(int c=0;c<NC;c++) if(isfree[c]) nh++;
        int cx,cy;
        if(nh>0){ int t=rnd(nh),h=-1; for(int c=0;c<NC;c++) if(isfree[c]){ if(t--==0){h=c;break;} } cx=h%N; cy=h/N; }
        else { cx=rnd(N); cy=rnd(N); }
        int R=RAD;
        int x0=cx-R,y0=cy-R,x1=cx+R,y1=cy+R;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=N)x1=N-1; if(y1>=N)y1=N-1;
        int nsaved=0;
        for(int c=0;c<NC;c++) sinS[c]=0;
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
            int slot=grid[x+y*N];
            if(slot>=0){ saved[nsaved++]=piecepid[slot]; dounplace(slot); }
        }
        // S = freed cells + holes inside the window
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++) if(isfree[x+y*N]) sinS[x+y*N]=1;
        // also include holes adjacent to removed pieces? (already free cells in window)
        for(int i=0;i<nsaved;i++){ for(int j=0;j<7;j++) sinS[pcell[saved[i]][j]]=1; }
        int Ssize=0; for(int c=0;c<NC;c++) if(sinS[c]) Ssize++;
        int target=nsaved+1;
        int ok=0;
        while(7*target<=Ssize){
            int r=solve_region(target,NL);
            if(r==1){ ok=1; break; }
            if(r<0) break;
            target++;
        }
        if(ok){
            for(int i=0;i<s_resultn;i++) doplace(s_result[i]);
            succ++;
        } else {
            for(int i=0;i<nsaved;i++) doplace(saved[i]);
            fail++;
        }
        record();
    }
    fprintf(stderr,"phase2 its %ld succ %ld fail %ld\n",its,succ,fail);
    savebest("/work/best.txt");
    printf("FINAL best %d\n",bestn);
    return 0;
}

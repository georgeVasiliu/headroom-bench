#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000
#define PC 7

static int shapes[8][PC][2];
static int nsh;
static int npl;
static int pl[MAXP][PC];
static int occ[NC];
static int blocked[MAXP];
static int cnt[NC];
static int cstart[NC+1], clist[MAXP*PC];

static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned long long)n); }

static void enumshapes(void){
    int P[PC][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][PC][2]; nsh=0;
    for(int t=0;t<8;t++){
        int c[PC][2];
        for(int i=0;i<PC;i++){int x=P[i][0],y=P[i][1];
            if(t&4) x=-x;
            for(int r=0;r<(t&3);r++){int nx=y,ny=-x;x=nx;y=ny;}
            c[i][0]=x;c[i][1]=y;}
        int mx=99,my=99; for(int i=0;i<PC;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
        for(int i=0;i<PC;i++){c[i][0]-=mx;c[i][1]-=my;}
        for(int i=0;i<PC;i++)for(int j=i+1;j<PC;j++) if(c[i][0]>c[j][0]||(c[i][0]==c[j][0]&&c[i][1]>c[j][1])){int a=c[i][0],b=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=a;c[j][1]=b;}
        int dup=0;
        for(int s=0;s<nsh;s++){int eq=1;for(int i=0;i<PC;i++) if(seen[s][i][0]!=c[i][0]||seen[s][i][1]!=c[i][1]) eq=0; if(eq)dup=1;}
        if(!dup){for(int i=0;i<PC;i++){seen[nsh][i][0]=c[i][0];seen[nsh][i][1]=c[i][1];}nsh++;}
    }
    memcpy(shapes,seen,sizeof(shapes));
}
static void enumplacements(void){
    npl=0;
    for(int s=0;s<nsh;s++){
        int w=0,h=0;
        for(int i=0;i<PC;i++){ if(shapes[s][i][0]>w)w=shapes[s][i][0]; if(shapes[s][i][1]>h)h=shapes[s][i][1]; }
        for(int ox=0;ox+w<N;ox++)for(int oy=0;oy+h<N;oy++){
            int id=npl;
            for(int i=0;i<PC;i++) pl[id][i]=(oy+shapes[s][i][1])*N+(ox+shapes[s][i][0]);
            npl++;
        }
    }
    memset(cnt,0,sizeof(cnt));
    for(int i=0;i<npl;i++) for(int k=0;k<PC;k++) cnt[pl[i][k]]++;
    cstart[0]=0; for(int c=0;c<NC;c++) cstart[c+1]=cstart[c]+cnt[c];
    int *pos=malloc(sizeof(int)*NC); memcpy(pos,cstart,sizeof(int)*NC);
    for(int i=0;i<npl;i++) for(int k=0;k<PC;k++) clist[pos[pl[i][k]]++]=i;
    free(pos);
}
static void resetState(void){
    memset(occ,0xff,sizeof(occ));
    memset(blocked,0,sizeof(blocked));
    for(int c=0;c<NC;c++) cnt[c]=cstart[c+1]-cstart[c];
}
static inline void doPlace(int id){
    for(int k=0;k<PC;k++){int c=pl[id][k]; occ[c]=id;
        for(int t=cstart[c];t<cstart[c+1];t++){int q=clist[t];
            if(++blocked[q]==1){ for(int m=0;m<PC;m++) cnt[pl[q][m]]--; }
        }
    }
}
static inline void undoPlace(int id){
    for(int k=0;k<PC;k++){int c=pl[id][k];
        for(int t=cstart[c];t<cstart[c+1];t++){int q=clist[t];
            if(--blocked[q]==0){ for(int m=0;m<PC;m++) cnt[pl[q][m]]++; }
        }
        occ[c]=-1;
    }
}
static int greedy(int *sol, int randomize){
    resetState();
    int np=0;
    while(1){
        int bestc=-1,bestv=1000000;
        for(int c=0;c<NC;c++){
            if(occ[c]>=0) continue;
            int v=cnt[c];
            if(v<=0) continue;
            if(v<bestv || (v==bestv && randomize && (rnd()&1))){ bestv=v; bestc=c; }
        }
        if(bestc<0) break;
        int cand[128],nc=0;
        for(int t=cstart[bestc];t<cstart[bestc+1];t++){int q=clist[t]; if(blocked[q]==0) cand[nc++]=q;}
        if(nc==0) { cnt[bestc]=0; continue; }
        int pick = randomize? cand[rndi(nc)] : cand[0];
        doPlace(pick); sol[np++]=pick;
    }
    return np;
}

/* ---------- window solver ---------- */
static int wcells[1024], nwc;
static int wpos[NC];
static int wfree[1024];
static int wpl[1024][400]; static int wnp[1024];  /* placements fully inside window, per cell-slot */
static int wplAll[20000]; static int nwplAll;
static int dfsBest;
static int dfsSol[200]; static int dfsCur[200]; static int dfsCurN;
static int dfsSolN;
static long nodes, nodeLimit;

static void dfs(int placed,int waste){
    if(placed>dfsBest){ dfsBest=placed; dfsSolN=dfsCurN; memcpy(dfsSol,dfsCur,sizeof(int)*dfsCurN); }
    if(nodes++>nodeLimit) return;
    /* count free */
    int freecnt=0, first=-1;
    for(int i=0;i<nwc;i++) if(wfree[i]){ freecnt++; if(first<0) first=i; }
    if(first<0) return;
    if(placed + freecnt/PC <= dfsBest) return;
    int slot=first;
    /* try placements */
    int *L=wpl[slot]; int nl=wnp[slot];
    /* order: random-ish */
    for(int a=nl-1;a>0;a--){int b=rndi(a+1); int tmp=L[a];L[a]=L[b];L[b]=tmp;}
    for(int a=0;a<nl;a++){
        int q=L[a]; int ok=1;
        for(int m=0;m<PC;m++){ if(!wfree[wpos[pl[q][m]]]){ok=0;break;} }
        if(!ok) continue;
        for(int m=0;m<PC;m++) wfree[wpos[pl[q][m]]]=0;
        dfsCur[dfsCurN++]=q;
        dfs(placed+1,waste);
        dfsCurN--;
        for(int m=0;m<PC;m++) wfree[wpos[pl[q][m]]]=1;
        if(nodes>nodeLimit) return;
    }
    /* waste this cell */
    wfree[slot]=0;
    dfs(placed,waste+1);
    wfree[slot]=1;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    long seed = argc>2? atol(argv[2]) : 12345;
    rngs ^= seed*2654435761ULL;
    enumshapes(); enumplacements();
    int *sol=malloc(sizeof(int)*MAXP);
    int *cur=malloc(sizeof(int)*MAXP);
    clock_t t0=clock();
    int np=greedy(sol,1);
    int best=np; memcpy(cur,sol,sizeof(int)*np); int curN=np;
    fprintf(stderr,"greedy %d\n",best);
    int iters=0;
    int WLO=6,WHI=11;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iters++;
        /* build occ from cur */
        resetState(); memset(occ,0xff,sizeof(occ));
        for(int i=0;i<curN;i++){ int id=cur[i]; for(int k=0;k<PC;k++) occ[pl[id][k]]=id; }
        int ww=WLO+rndi(WHI-WLO+1), wh=WLO+rndi(WHI-WLO+1);
        int x0=rndi(N-ww+1), y0=rndi(N-wh+1);
        /* window cells */
        nwc=0;
        for(int y=y0;y<y0+wh;y++)for(int x=x0;x<x0+ww;x++){ wcells[nwc++]=y*N+x; }
        /* remove pieces intersecting window */
        int removed[400], nr=0;
        static char seenid[MAXP];
        for(int i=0;i<nwc;i++){ int id=occ[wcells[i]]; if(id>=0){ 
            int dup=0; for(int j=0;j<nr;j++) if(removed[j]==id) dup=1;
            if(!dup) removed[nr++]=id; } }
        /* new current without removed */
        int newN=0; static int tmpSol[MAXP];
        for(int i=0;i<curN;i++){ int id=cur[i]; int isrem=0; for(int j=0;j<nr;j++) if(removed[j]==id){isrem=1;break;} if(!isrem) tmpSol[newN++]=id; }
        /* mark occ for remaining */
        memset(occ,0xff,sizeof(occ));
        for(int i=0;i<newN;i++){int id=tmpSol[i]; for(int k=0;k<PC;k++) occ[pl[id][k]]=id;}
        /* window free flags */
        for(int i=0;i<nwc;i++) wfree[i]=1;
        for(int i=0;i<nwc;i++) wpos[wcells[i]]=i;
        /* per-slot placement lists */
        for(int i=0;i<nwc;i++) wnp[i]=0;
        for(int i=0;i<nwc;i++){ int c=wcells[i];
            for(int t=cstart[c];t<cstart[c+1];t++){ int q=clist[t]; int ok=1;
                for(int m=0;m<PC;m++){ int cc=pl[q][m]; if(cc<0){ok=0;break;} 
                    int cx=cc%N, cy=cc/N; if(cx<x0||cx>=x0+ww||cy<y0||cy>=y0+wh){ok=0;break;} }
                if(ok){ wpl[i][wnp[i]++]=q; } }
        }
        dfsBest=0; dfsSolN=0; dfsCurN=0; nodes=0; nodeLimit=20000;
        dfs(0,0);
        if(dfsBest>nr){
            /* improve: add dfsSol */
            for(int i=0;i<dfsSolN;i++) tmpSol[newN++]=dfsSol[i];
            memcpy(cur,tmpSol,sizeof(int)*newN); curN=newN;
            if(curN>best){ best=curN; fprintf(stderr,"it %d best %d\n",iters,best);
                FILE*f=fopen("/work/best.txt","w");
                for(int i=0;i<curN;i++){ for(int k=0;k<PC;k++) fprintf(f,"%s%d %d",k?" ":"",pl[cur[i]][k]%N,pl[cur[i]][k]/N); fprintf(f,"\n"); }
                fclose(f);
            }
        } else if(dfsBest==nr && (rnd()&3)==0){
            for(int i=0;i<dfsSolN;i++) tmpSol[newN++]=dfsSol[i];
            memcpy(cur,tmpSol,sizeof(int)*newN); curN=newN;
        }
    }
    fprintf(stderr,"done iters=%d best=%d\n",iters,best);
    return 0;
}

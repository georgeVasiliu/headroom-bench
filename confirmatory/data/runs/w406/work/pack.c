#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define W 35
#define MAXP 400
#define MAXPL 17000

static inline double nowt(void){ return (double)clock()/CLOCKS_PER_SEC; }
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int nsh=0; int sh[8][7][2];
void normsh(int c[7][2], int out[7][2]){
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
    int t[7][2];
    for(int i=0;i<7;i++){ t[i][0]=c[i][0]-mx; t[i][1]=c[i][1]-my; }
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
        if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
    memcpy(out,t,sizeof(t));
}
int same(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void genshapes(void){
    int cur[7][2];memcpy(cur,base,sizeof(base));
    int cand[8][7][2];int nc=0;
    for(int r=0;r<4;r++){
        int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
        memcpy(cur,nx,sizeof(cur));
        int o[7][2];normsh(cur,o);
        int dup=0;for(int k=0;k<nc;k++)if(same(cand[k],o))dup=1;
        if(!dup)memcpy(cand[nc++],o,sizeof(o));
        int rf[7][2];for(int i=0;i<7;i++){rf[i][0]=-cur[i][0];rf[i][1]=cur[i][1];}
        normsh(rf,o);dup=0;for(int k=0;k<nc;k++)if(same(cand[k],o))dup=1;
        if(!dup)memcpy(cand[nc++],o,sizeof(o));
    }
    nsh=nc;memcpy(sh,cand,sizeof(cand));
}

int NP=0;
int plcell[MAXPL][7];
unsigned long long plmask[MAXPL][W];
int plbb[MAXPL][4];
int cstart[NN+1];
int *clist;
int blocked[MAXPL];

unsigned char owner[NN];
unsigned long long occ[W];
int cnt[NN];

int curcell[MAXP][7];
int ncur=0;
int bestcell[MAXP][7];
int nbest=0;
const char *outfile;

static inline int occupied(int c){return (occ[c>>6]>>(c&63))&1ULL;}
static inline void setbit(int c){occ[c>>6]|=1ULL<<(c&63);}
static inline void clrbit(int c){occ[c>>6]&=~(1ULL<<(c&63));}

void buildpl(void){
    NP=0;
    for(int s=0;s<nsh;s++){
        int mw=0,mh=0;
        for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
        for(int dx=0;dx+mw<N;dx++)for(int dy=0;dy+mh<N;dy++){
            int p=NP;memset(plmask[p],0,sizeof(plmask[p]));
            for(int i=0;i<7;i++){int x=sh[s][i][0]+dx,y=sh[s][i][1]+dy;int idx=y*N+x;plcell[p][i]=idx;plmask[p][idx>>6]|=1ULL<<(idx&63);}
            plbb[p][0]=dx;plbb[p][1]=dx+mw;plbb[p][2]=dy;plbb[p][3]=dy+mh;
            NP++;
        }
    }
    int cc[NN];memset(cc,0,sizeof(cc));
    for(int p=0;p<NP;p++)for(int i=0;i<7;i++)cc[plcell[p][i]]++;
    cstart[0]=0;for(int c=0;c<NN;c++)cstart[c+1]=cstart[c]+cc[c];
    clist=malloc(sizeof(int)*(size_t)cstart[NN]);
    int fill[NN];memcpy(fill,cstart,sizeof(cc));
    for(int p=0;p<NP;p++)for(int i=0;i<7;i++){int c=plcell[p][i];clist[fill[c]++]=p;}
}

static inline int fits(int p){
    const unsigned long long*m=plmask[p];
    for(int w=0;w<W;w++)if(m[w]&occ[w])return 0;
    return 1;
}

void place(int p){
    int id=ncur++;
    for(int i=0;i<7;i++){int c=plcell[p][i];curcell[id][i]=c;owner[c]=(unsigned char)id;setbit(c);}
    for(int i=0;i<7;i++){
        int c=plcell[p][i];
        for(int k=cstart[c];k<cstart[c+1];k++){
            int q=clist[k];
            if(blocked[q]++==0){
                for(int j=0;j<7;j++){int d=plcell[q][j];if(!occupied(d))cnt[d]--;}
            }
        }
    }
}
void unplace(int id){
    for(int i=0;i<7;i++){int c=curcell[id][i];owner[c]=255;clrbit(c);}
    for(int i=0;i<7;i++){
        int c=curcell[id][i];
        for(int k=cstart[c];k<cstart[c+1];k++){
            int q=clist[k];
            if(--blocked[q]==0){
                for(int j=0;j<7;j++){int d=plcell[q][j];cnt[d]++;}
            }
        }
    }
    ncur--;
    if(id!=ncur){
        memcpy(curcell[id],curcell[ncur],sizeof(curcell[id]));
        for(int i=0;i<7;i++)owner[curcell[id][i]]=(unsigned char)id;
    }
}

void clearboard(void){
    memset(occ,0,sizeof(occ));memset(owner,255,sizeof(owner));
    memset(blocked,0,sizeof(int)*NP);
    ncur=0;
    for(int c=0;c<NN;c++)cnt[c]=cstart[c+1]-cstart[c];
}

void rebuild(void){
    memset(occ,0,sizeof(occ));memset(owner,255,sizeof(owner));
    for(int i=0;i<ncur;i++)for(int j=0;j<7;j++){int c=curcell[i][j];owner[c]=(unsigned char)i;setbit(c);}
    for(int p=0;p<NP;p++){int b=0;for(int i=0;i<7;i++)if(occupied(plcell[p][i]))b++;blocked[p]=b;}
    for(int c=0;c<NN;c++){int v=0;if(!occupied(c)){for(int k=cstart[c];k<cstart[c+1];k++)if(fits(clist[k]))v++;}cnt[c]=v;}
}

void save(void){
    FILE *f=fopen(outfile,"w");
    for(int i=0;i<ncur;i++){
        for(int j=0;j<7;j++){int c=curcell[i][j];fprintf(f,"%d %d",c%N,c/N);if(j<6)fputc(' ',f);}
        fputc('\n',f);
    }
    fclose(f);
}

void record(void){
    if(ncur>nbest){nbest=ncur;memcpy(bestcell,curcell,sizeof(curcell));save();}
}

/* remove a set of pieces (ids), compacting the list */
void removeSet(int *rem,int nrem){
    static char isrem[MAXP];
    for(int i=0;i<nrem;i++)isrem[rem[i]]=1;
    for(int i=0;i<nrem;i++){
        int id=rem[i];
        for(int j=0;j<7;j++){
            int c=curcell[id][j];
            owner[c]=255;clrbit(c);
        }
    }
    for(int i=0;i<nrem;i++){
        int id=rem[i];
        for(int j=0;j<7;j++){
            int c=curcell[id][j];
            for(int k=cstart[c];k<cstart[c+1];k++){
                int q=clist[k];
                if(--blocked[q]==0){for(int z=0;z<7;z++)cnt[plcell[q][z]]++;}
            }
        }
    }
    /* compact */
    int w=0;
    for(int i=0;i<ncur;i++){
        if(isrem[i])continue;
        if(w!=i)memcpy(curcell[w],curcell[i],sizeof(curcell[w]));
        w++;
    }
    ncur=w;
    for(int i=0;i<ncur;i++)for(int j=0;j<7;j++)owner[curcell[i][j]]=(unsigned char)i;
    for(int i=0;i<nrem;i++)isrem[rem[i]]=0;
}

/* ---------- greedy ---------- */
int cand[400];
void greedy(void){
    clearboard();
    for(;;){
        int bc=-1,bv=1<<30;
        for(int c=0;c<NN;c++){
            if(occupied(c))continue;
            int v=cnt[c];
            if(v>0&&v<bv){bv=v;bc=c;if(v==1)break;}
        }
        if(bc<0)break;
        int nc=0;
        for(int k=cstart[bc];k<cstart[bc+1];k++){int p=clist[k];if(fits(p))cand[nc++]=p;}
        place(cand[rndi(nc)]);
    }
    record();
}

/* ---------- randomized DFS with node cap (full board) ---------- */
long nodes; long nodeCap;
void dfsfull(int lim){
    if(++nodes>nodeCap)return;
    int bc=-1,bv=1<<30;
    for(int c=0;c<NN;c++){
        if(occupied(c))continue;
        int v=cnt[c];
        if(v>0&&v<bv){bv=v;bc=c;if(v==1)break;}
    }
    if(bc<0){record();return;}
    int nc=0;
    for(int k=cstart[bc];k<cstart[bc+1];k++){int p=clist[k];if(fits(p))cand[nc++]=p;}
    if(nc==0)return;
    /* shuffle */
    for(int i=nc-1;i>0;i--){int j=rndi(i+1);int t=cand[i];cand[i]=cand[j];cand[j]=t;}
    int l=nc<lim?nc:lim;
    for(int i=0;i<l;i++){
        place(cand[i]);
        dfsfull(lim);
        unplace(ncur-1);
        if(nodes>nodeCap)return;
    }
}

/* ---------- local search over window ---------- */
#define KS 11
int lid[NN];
int lcell[KS*KS];
int nlcell;
unsigned long long lpl[3000];
int lplidx[3000];
int lbycell[KS*KS][130];
int lbycnt[KS*KS];
int bestSel[32];int nbestSel;
int lbest;int lnodes;int lcap;

void dfsl(unsigned long long freeM,int c2,int *sel,int seln){
    if(c2>lbest){lbest=c2;nbestSel=seln;memcpy(bestSel,sel,sizeof(int)*seln);}
    if(++lnodes>lcap)return;
    if(c2+__builtin_popcountll(freeM)/7<=lbest)return;
    int i=__builtin_ctzll(freeM);
    unsigned long long f2=freeM&~(1ULL<<i);
    int *lst=lbycell[i];int ln=lbycnt[i];
    for(int k=0;k<ln;k++){
        unsigned long long p=lpl[lst[k]];
        if(p&~freeM)continue;
        sel[seln]=lst[k];
        dfsl(freeM&~p,c2+1,sel,seln+1);
        if(lnodes>lcap)return;
    }
    dfsl(f2,c2,sel,seln);
}

void addCells(int *cells){
    int id=ncur++;
    for(int j=0;j<7;j++){int c=cells[j];curcell[id][j]=c;owner[c]=(unsigned char)id;setbit(c);}
    for(int j=0;j<7;j++){
        int c=cells[j];
        for(int k=cstart[c];k<cstart[c+1];k++){
            int q=clist[k];
            if(blocked[q]++==0){for(int z=0;z<7;z++){int d=plcell[q][z];if(!occupied(d))cnt[d]--;}}
        }
    }
}
long lnsIters=0,lnsAcc=0;
void lnsStep(int K2,int capmul){
    int wx,wy;
    if(rnd()&1){
        /* center on a free cell */
        int c; int tries=0;
        do{ c=rndi(NN); tries++; }while(occupied(c)&&tries<20);
        wx=c%N-K2/2; wy=c/N-K2/2;
        if(wx<0)wx=0; if(wy<0)wy=0; if(wx>N-K2)wx=N-K2; if(wy>N-K2)wy=N-K2;
    } else { wx=rndi(N-K2+1); wy=rndi(N-K2+1); }
    int rem[256];int nrem=0;
    static char seen[MAXP];
    for(int y=wy;y<wy+K2;y++)for(int x=wx;x<wx+K2;x++){
        int c=y*N+x;int o=owner[c];
        if(o!=255&&!seen[o]){seen[o]=1;rem[nrem++]=o;}
    }
    for(int i=0;i<nrem;i++)seen[rem[i]]=0;
    int remcells[256][7];
    for(int i=0;i<nrem;i++)memcpy(remcells[i],curcell[rem[i]],sizeof(remcells[i]));
    removeSet(rem,nrem);
    nlcell=0;
    for(int y=wy;y<wy+K2;y++)for(int x=wx;x<wx+K2;x++){
        int c=y*N+x;
        if(!occupied(c)){lid[c]=nlcell;lcell[nlcell]=c;nlcell++;}
    }
    int nlpl=0;
    for(int y=wy;y<wy+K2;y++)for(int x=wx;x<wx+K2;x++){
        int c=y*N+x;if(occupied(c))continue;
        for(int k=cstart[c];k<cstart[c+1];k++){
            int p=clist[k];
            if(plbb[p][0]<wx||plbb[p][1]>wx+K2-1||plbb[p][2]<wy||plbb[p][3]>wy+K2-1)continue;
            if(!fits(p))continue;
            unsigned long long m=0;
            for(int i=0;i<7;i++)m|=1ULL<<lid[plcell[p][i]];
            int dup=0;
            for(int z=0;z<nlpl;z++)if(lpl[z]==m){dup=1;break;}
            if(dup)continue;
            lpl[nlpl]=m;lplidx[nlpl]=p;
            unsigned long long mm=m;
            while(mm){int b=__builtin_ctzll(mm);mm&=mm-1;lbycell[b][lbycnt[b]++]=nlpl;}
            nlpl++;
        }
    }
    unsigned long long freeM=(nlcell>=64)?~0ULL:((1ULL<<nlcell)-1);
    lbest=0;lnodes=0;lcap=2000+nlpl*capmul;
    int sel[32];
    dfsl(freeM,0,sel,0);
    for(int i=0;i<nbestSel;i++)place(lplidx[bestSel[i]]);
    lnsIters++;
    if(nbestSel>=nrem){
        lnsAcc++;
        record();
    } else {
        for(int i=0;i<nbestSel;i++)unplace(ncur-1);
        for(int i=0;i<nrem;i++) addCells(remcells[i]);
    }
    for(int i=0;i<nlcell;i++){lid[lcell[i]]=-1;lbycnt[i]=0;}
}

int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):20.0;
    rs=argc>2?strtoull(argv[2],0,10):12345;
    outfile=argc>3?argv[3]:"sol.txt";
    int K=argc>4?atoi(argv[4]):7;
    int capmul=argc>5?atoi(argv[5]):80;
    genshapes();buildpl();
    fprintf(stderr,"shapes=%d placements=%d K=%d\n",nsh,NP,K);
    double t0=nowt();
    double tg=t0+tlim*0.2;
    long iters=0;
    while(nowt()<tg){greedy();iters++;}
    fprintf(stderr,"greedy iters=%ld best=%d\n",iters,nbest);
    /* randomized DFS restarts */
    double tg2=t0+tlim*0.5;
    long dfsr=0;
    while(nowt()<tg2){
        clearboard();
        nodeCap=3000;
        nodes=0;
        dfsfull(3);
        dfsr++;
    }
    fprintf(stderr,"dfs restarts=%ld best=%d\n",dfsr,nbest);
    /* LNS */
    rebuild();
    while(nowt()<t0+tlim){
        int kk=K;
        if(rnd()%4==0) kk=K+1;
        if(kk>N)kk=N;
        lnsStep(kk,capmul);
    }
    fprintf(stderr,"lns iters=%ld acc=%ld\n",lnsIters,lnsAcc);
    memcpy(curcell,bestcell,sizeof(curcell));ncur=nbest;
    save();
    fprintf(stderr,"final best=%d\n",nbest);
    return 0;
}

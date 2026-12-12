#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define W 35
#define MAXP 400
#define MAXPL 17000

typedef unsigned __int128 u128;
static inline int pc128(u128 x){ return __builtin_popcountll((unsigned long long)x)+__builtin_popcountll((unsigned long long)(x>>64)); }
static inline int ctz128(u128 x){ unsigned long long lo=(unsigned long long)x; if(lo)return __builtin_ctzll(lo); return 64+__builtin_ctzll((unsigned long long)(x>>64)); }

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
            if(blocked[q]++==0){for(int j=0;j<7;j++){int d=plcell[q][j];if(!occupied(d))cnt[d]--;}}
        }
    }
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
void unplace(int id){
    for(int i=0;i<7;i++){int c=curcell[id][i];owner[c]=255;clrbit(c);}
    for(int i=0;i<7;i++){
        int c=curcell[id][i];
        for(int k=cstart[c];k<cstart[c+1];k++){
            int q=clist[k];
            if(--blocked[q]==0){for(int j=0;j<7;j++)cnt[plcell[q][j]]++;}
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

void removeSet(int *rem,int nrem){
    static char isrem[MAXP];
    for(int i=0;i<nrem;i++)isrem[rem[i]]=1;
    for(int i=0;i<nrem;i++){int id=rem[i];for(int j=0;j<7;j++){int c=curcell[id][j];owner[c]=255;clrbit(c);}}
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

/* greedy fill of free cells */
int cand[400];
void fillGreedy(void){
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
        if(nc==0)break;
        place(cand[rndi(nc)]);
    }
    record();
}

/* ---- LNS ---- */
#define KS 12
int lid[NN];
int lcell[KS*KS+64];
int nlcell;
u128 lpl[4000];
int lplidx[4000];
int lbycell[KS*KS+64][130];
int lbycnt[KS*KS+64];
int bestSel[32];int nbestSel;
int lbest;int lnodes;int lcap;

void dfsl(u128 freeM,int c2,int *sel,int seln){
    if(c2>lbest){lbest=c2;nbestSel=seln;memcpy(bestSel,sel,sizeof(int)*seln);}
    if(++lnodes>lcap)return;
    if(c2+pc128(freeM)/7<=lbest)return;
    int i=ctz128(freeM);
    u128 f2=freeM&~((u128)1<<i);
    int *lst=lbycell[i];int ln=lbycnt[i];
    for(int k=0;k<ln;k++){
        u128 p=lpl[lst[k]];
        if(p&~freeM)continue;
        sel[seln]=lst[k];
        dfsl(freeM&~p,c2+1,sel,seln+1);
        if(lnodes>lcap)return;
    }
    dfsl(f2,c2,sel,seln);
}

long lnsIters=0,lnsAcc=0,lnsBig=0,lnsSkip=0;
void lnsStep(int K2,int capmul){
    int wx,wy;
    if(rnd()&1){
        int c;int tries=0;
        do{c=rndi(NN);tries++;}while(occupied(c)&&tries<30);
        wx=c%N-K2/2;wy=c/N-K2/2;
        if(wx<0)wx=0;if(wy<0)wy=0;if(wx>N-K2)wx=N-K2;if(wy>N-K2)wy=N-K2;
    } else { wx=rndi(N-K2+1);wy=rndi(N-K2+1); }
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
    /* build region: free cells in window + all cells of removed pieces */
    nlcell=0;
    for(int i=0;i<nrem;i++)for(int j=0;j<7;j++){
        int c=remcells[i][j];
        if(lid[c]<0){lid[c]=nlcell;lcell[nlcell++]=c;}
    }
    for(int y=wy;y<wy+K2;y++)for(int x=wx;x<wx+K2;x++){
        int c=y*N+x;
        if(!occupied(c)&&lid[c]<0){lid[c]=nlcell;lcell[nlcell++]=c;}
    }
    if(nlcell>KS*KS+64){ /* too big, revert */
        for(int i=0;i<nlcell;i++)lid[lcell[i]]=-1;
        for(int i=0;i<nrem;i++)addCells(remcells[i]);
        lnsSkip++;
        return;
    }
    int nlpl=0;
    for(int i=0;i<nlcell;i++){
        int c=lcell[i];
        for(int k=cstart[c];k<cstart[c+1];k++){
            int p=clist[k];
            if(!fits(p))continue;
            u128 m=0;int ok=1;
            for(int z=0;z<7;z++){int d=plcell[p][z];int l=lid[d];if(l<0){ok=0;break;}m|=(u128)1<<l;}
            if(!ok)continue;
            int dup=0;
            for(int z=0;z<nlpl;z++)if(lpl[z]==m){dup=1;break;}
            if(dup)continue;
            lpl[nlpl]=m;lplidx[nlpl]=p;
            u128 mm=m;
            while(mm){int b=ctz128(mm);mm&=mm-1;lbycell[b][lbycnt[b]++]=nlpl;}
            nlpl++;
        }
    }
    u128 freeM=(nlcell>=128)?~(u128)0:(((u128)1<<nlcell)-1);
    lbest=0;lnodes=0;lcap=3000+nlpl*capmul;
    int sel[32];
    dfsl(freeM,0,sel,0);
    for(int i=0;i<nbestSel;i++)place(lplidx[bestSel[i]]);
    lnsIters++;
    if(nbestSel>=nrem){
        lnsAcc++;
        if(nbestSel>nrem)lnsBig++;
        record();
    } else {
        for(int i=0;i<nbestSel;i++)unplace(ncur-1);
        for(int i=0;i<nrem;i++)addCells(remcells[i]);
    }
    for(int i=0;i<nlcell;i++){lid[lcell[i]]=-1;lbycnt[i]=0;}
}

int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):20.0;
    rs=argc>2?strtoull(argv[2],0,10):12345;
    outfile=argc>3?argv[3]:"sol.txt";
    int K=argc>4?atoi(argv[4]):6;
    int capmul=argc>5?atoi(argv[5]):60;
    genshapes();buildpl();
    for(int i=0;i<NN;i++)lid[i]=-1;
    fprintf(stderr,"shapes=%d placements=%d K=%d capmul=%d\n",nsh,NP,K,capmul);
    double t0=nowt();
    clearboard();
    if(argc>6){
        FILE *f=fopen(argv[6],"r");
        int v[14];
        while(1){
            int ok=1;
            for(int i=0;i<14;i++){if(fscanf(f,"%d",&v[i])!=1){ok=0;break;}}
            if(!ok)break;
            int id=ncur++;
            for(int i=0;i<7;i++){int c=v[2*i+1]*N+v[2*i];curcell[id][i]=c;owner[c]=(unsigned char)id;setbit(c);}
        }
        fclose(f);
        for(int p=0;p<NP;p++){int b=0;for(int i=0;i<7;i++)if(occupied(plcell[p][i]))b++;blocked[p]=b;}
        for(int c=0;c<NN;c++){int vv=0;if(!occupied(c)){for(int k=cstart[c];k<cstart[c+1];k++)if(fits(clist[k]))vv++;}cnt[c]=vv;}
        fprintf(stderr,"loaded %d pieces\n",ncur);
        record();
    }
    fillGreedy();
    fprintf(stderr,"after greedy fill: %d\n",nbest);
    /* LNS on the whole board */
    rebuild();
    while(nowt()<t0+tlim){
        int kk=K;
        if(rnd()%3==0)kk=K+1;
        if(rnd()%8==0)kk=K+2;
        lnsStep(kk,capmul);
    }
    fprintf(stderr,"lns iters=%ld acc=%ld big=%ld skip=%ld\n",lnsIters,lnsAcc,lnsBig,lnsSkip);
    memcpy(curcell,bestcell,sizeof(curcell));ncur=nbest;
    save();
    fprintf(stderr,"final best=%d\n",nbest);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000

static int ori[8][7][2];
static int nori;
static int pcell[MAXP][7];
static int pcx[MAXP], pcy[MAXP];
static int NP;
static int cpl[NC][80];
static int ncpl[NC];

static int occ[NC];        /* p+1, 0 free, -1 dead */
static int cnt[NC];        /* feasible placements covering free cell */
static int sol[MAXP], nsol;
static int best[MAXP], nbest;
static int inSol[MAXP];
static int mark[MAXP], stamp=0;
static int deadlist[NC], ndead;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>11); }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }

static void build(void){
    int P[7][2] = {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int seen[8][7][2]; int nseen=0;
    int cur[7][2], tmp[7][2];
    for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        for(int i=0;i<7;i++){cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1];}
        for(int m=0;m<2;m++){
            int cc[7][2];
            for(int i=0;i<7;i++){ cc[i][0]= m? -cur[i][0]:cur[i][0]; cc[i][1]=cur[i][1]; }
            int mx=cc[0][0],my=cc[0][1];
            for(int i=0;i<7;i++){ if(cc[i][0]<mx)mx=cc[i][0]; if(cc[i][1]<my)my=cc[i][1]; }
            int nrm[7][2];
            for(int i=0;i<7;i++){ nrm[i][0]=cc[i][0]-mx; nrm[i][1]=cc[i][1]-my; }
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
                if(nrm[j][0]<nrm[i][0]||(nrm[j][0]==nrm[i][0]&&nrm[j][1]<nrm[i][1])){
                    int a=nrm[i][0],b=nrm[i][1]; nrm[i][0]=nrm[j][0];nrm[i][1]=nrm[j][1];nrm[j][0]=a;nrm[j][1]=b;}
            }
            int dup=0;
            for(int k=0;k<nseen;k++){ int same=1; for(int i=0;i<7;i++) if(seen[k][i][0]!=nrm[i][0]||seen[k][i][1]!=nrm[i][1]) same=0; if(same){dup=1;break;} }
            if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=nrm[i][0];seen[nseen][i][1]=nrm[i][1];} nseen++; }
        }
    }
    nori=nseen;
    for(int i=0;i<nori;i++)for(int j=0;j<7;j++){ori[i][j][0]=seen[i][j][0];ori[i][j][1]=seen[i][j][1];}
    NP=0;
    for(int o=0;o<nori;o++){
        int w=0,h=0;
        for(int j=0;j<7;j++){ if(ori[o][j][0]+1>w)w=ori[o][j][0]+1; if(ori[o][j][1]+1>h)h=ori[o][j][1]+1; }
        for(int x=0;x+w<=N;x++)for(int y=0;y+h<=N;y++){
            if(NP>=MAXP){fprintf(stderr,"overflow\n");exit(1);}
            int cx=0,cy=0;
            for(int j=0;j<7;j++){ int c=(y+ori[o][j][1])*N+(x+ori[o][j][0]); pcell[NP][j]=c; cx+=x+ori[o][j][0]; cy+=y+ori[o][j][1]; }
            pcx[NP]=cx/7; pcy[NP]=cy/7;
            NP++;
        }
    }
    for(int c=0;c<NC;c++) ncpl[c]=0;
    for(int p=0;p<NP;p++)for(int j=0;j<7;j++){ int c=pcell[p][j]; cpl[c][ncpl[c]++]=p; }
    for(int c=0;c<NC;c++){ occ[c]=0; cnt[c]=ncpl[c]; }
    memset(inSol,0,sizeof inSol); memset(mark,0,sizeof mark);
}
static inline int okp(int p){ for(int j=0;j<7;j++) if(occ[pcell[p][j]]) return 0; return 1; }

static inline void doPlace(int p){
    stamp++;
    for(int j=0;j<7;j++){
        int c=pcell[p][j];
        int *lst=cpl[c]; int n=ncpl[c];
        for(int k=0;k<n;k++){ int q=lst[k]; if(mark[q]==stamp) continue; mark[q]=stamp;
            if(okp(q)){ for(int t=0;t<7;t++) cnt[pcell[q][t]]--; } }
    }
    for(int j=0;j<7;j++) occ[pcell[p][j]]=p+1;
    inSol[p]=1; sol[nsol++]=p;
}
static inline void doRemove(int p){
    for(int j=0;j<7;j++) occ[pcell[p][j]]=0;
    inSol[p]=0;
    stamp++;
    for(int j=0;j<7;j++){
        int c=pcell[p][j];
        int *lst=cpl[c]; int n=ncpl[c];
        for(int k=0;k<n;k++){ int q=lst[k]; if(mark[q]==stamp) continue; mark[q]=stamp;
            if(okp(q)){ for(int t=0;t<7;t++) cnt[pcell[q][t]]++; } }
    }
}

static int target[NC];
static int addedList[MAXP], bestAddedList[MAXP];
static int nadd, bestAdd, nodecap; static long nodes4;
static int nt4;

static void dfsrep(void){
    if(nodes4>nodecap) return;
    nodes4++;
    int bc=-1,bcnt=1000000,freecnt=0;
    for(int i=0;i<nt4;i++){
        int c=target[i];
        if(occ[c]) continue;
        freecnt++;
        int v=cnt[c];
        if(v<bcnt){ bcnt=v; bc=c; if(v==0) break; }
    }
    if(bc<0){ if(nadd>bestAdd){ bestAdd=nadd; memcpy(bestAddedList,addedList,sizeof(int)*nadd);} return; }
    if(nadd + freecnt/7 <= bestAdd) return;
    if(bcnt>0){
        int *lst=cpl[bc]; int n=ncpl[bc];
        for(int j=0;j<n;j++){
            int q=lst[j]; if(!okp(q)) continue;
            doPlace(q); addedList[nadd++]=q;
            dfsrep();
            nadd--; doRemove(q);
            if(nodes4>nodecap) return;
        }
    }
    occ[bc]=-1;
    dfsrep();
    occ[bc]=0;
}

static int repair(int nt, int *added){
    int nsol_save=nsol;
    nt4=nt; nodes4=0; nadd=0; bestAdd=0;
    /* greedy first for a bound */
    {
        int na=0, ndead=0;
        while(1){
            int bc=-1,bcnt=1000000;
            for(int i=0;i<nt;i++){ int c=target[i]; if(occ[c]) continue; int v=cnt[c];
                if(v<bcnt){ bcnt=v; bc=c; if(v<=1) break; } }
            if(bc<0) break;
            if(bcnt==0){ occ[bc]=-1; deadlist[ndead++]=bc; continue; }
            int *lst=cpl[bc]; int n=ncpl[bc];
            int p=-1; double bs=-1.0;
            for(int j=0;j<n;j++){ int q=lst[j]; if(!okp(q)) continue;
                double sc=0.0;
                for(int t=0;t<7;t++){ int v=cnt[pcell[q][t]]; sc += 1.0/(double)(v+1); }
                sc *= (0.85 + 0.3*((double)(rnd()%1000)/1000.0));
                if(sc>bs){ bs=sc; p=q; } }
            if(p<0){ occ[bc]=-1; deadlist[ndead++]=bc; continue; }
            doPlace(p); addedList[na++]=p;
        }
        for(int i=0;i<ndead;i++) occ[deadlist[i]]=0;
        bestAdd=na; memcpy(bestAddedList,addedList,sizeof(int)*na);
        /* undo greedy */
        for(int i=0;i<na;i++) doRemove(addedList[i]);
        nadd=0;
    }
    dfsrep();
    nsol=nsol_save;
    for(int i=0;i<bestAdd;i++) doPlace(bestAddedList[i]);
    memcpy(added,bestAddedList,sizeof(int)*bestAdd);
    return bestAdd;
}

static void writeSol(const char *fn){
    char tmp[256]; snprintf(tmp,sizeof tmp,"%s.tmp",fn);
    FILE *f=fopen(tmp,"w");
    if(!f) return;
    for(int i=0;i<nbest;i++){
        int p=best[i];
        for(int j=0;j<7;j++){ int c=pcell[p][j]; fprintf(f,"%d %d%s",c%N,c/N,(j==6)?"\n":" "); }
    }
    fclose(f);
    rename(tmp,fn);
}

static int findPlacement(int *cells){
    int c0=cells[0];
    for(int k=0;k<ncpl[c0];k++){
        int p=cpl[c0][k];
        int hit=0;
        for(int j=0;j<7;j++){ int c=pcell[p][j]; for(int t=0;t<7;t++) if(cells[t]==c){hit++;break;} }
        if(hit==7) return p;
    }
    return -1;
}

static void loadSeed(const char *fn){
    FILE *f=fopen(fn,"r");
    if(!f) return;
    char line[512];
    while(fgets(line,sizeof line,f)){
        int v[14]; int n=0; char *q=line;
        while(n<14){ while(*q==' '||*q=='\t')q++; if(*q=='\n'||*q==0)break; v[n++]=strtol(q,&q,10); }
        if(n<14) continue;
        int cells[7];
        for(int i=0;i<7;i++) cells[i]=v[2*i+1]*N+v[2*i];
        int p=findPlacement(cells);
        if(p>=0 && okp(p)) doPlace(p);
    }
    fclose(f);
}

static int oldsol[MAXP], rbuf[MAXP], added[MAXP];

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 20.0;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
    rs = seed*2654435761ULL + 88172645463325252ULL;
    build();
    nodecap = argc>4? atol(argv[4]) : 3000;
    if(argc>3 && strcmp(argv[3],"-")!=0) loadSeed(argv[3]);
    else {
        int nt=0; for(int c=0;c<NC;c++) target[nt++]=c;
        repair(nt,added);
    }
    nbest=nsol; memcpy(best,sol,sizeof(int)*nsol); writeSol("/work/solution.txt");
    fprintf(stderr,"init %d\n",nsol);
    clock_t t0=clock();
    long it=0, lastimp=0;
    while(1){
        if((it&31)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
        it++;
        int W = 6+rndn(11), H = 6+rndn(11);
        int x0,y0;
        if(rndn(100)<65){ /* boundary biased */
            if(rndn(2)){ x0 = (rndn(2)? 0 : N-W); y0 = rndn(N-H+1); }
            else { y0 = (rndn(2)? 0 : N-H); x0 = rndn(N-W+1); }
        } else { x0=rndn(N-W+1); y0=rndn(N-H+1); }
        int x1=x0+W-1, y1=y0+H-1;
        int nold=nsol; memcpy(oldsol,sol,sizeof(int)*nsol);
        int nrf=0;
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
            int c=y*N+x;
            if(occ[c]<=0) continue;
            int p=occ[c]-1;
            if(!inSol[p]) continue;
            doRemove(p); rbuf[nrf++]=p;
        }
        int ns2=0;
        for(int i=0;i<nsol;i++){ int p=sol[i]; if(inSol[p]) sol[ns2++]=p; }
        nsol=ns2;
        int ex0=x0-2,ex1=x1+2,ey0=y0-2,ey1=y1+2;
        if(ex0<0)ex0=0; if(ey0<0)ey0=0; if(ex1>=N)ex1=N-1; if(ey1>=N)ey1=N-1;
        int nt=0;
        for(int y=ey0;y<=ey1;y++)for(int x=ex0;x<=ex1;x++){ int c=y*N+x; if(!occ[c]) target[nt++]=c; }
        int na=repair(nt,added);
        int delta = na - nrf;
        int accept;
        if(delta>0) accept=1;
        else if(delta==0) accept = (rndn(100)<80);
        else { double pr=exp((double)delta/0.45); accept = ((double)(rnd()%1000000)/1000000.0 < pr); }
        if(accept){
            if(nsol>nbest){ nbest=nsol; memcpy(best,sol,sizeof(int)*nsol); writeSol("/work/solution.txt"); lastimp=it;
                fprintf(stderr,"it=%ld best=%d t=%.1f\n",it,nbest,(double)(clock()-t0)/CLOCKS_PER_SEC); }
        } else {
            for(int i=0;i<na;i++) doRemove(added[i]);
            for(int i=0;i<nrf;i++) doPlace(rbuf[i]);
            memcpy(sol,oldsol,sizeof(int)*nold); nsol=nold;
        }
        if(it-lastimp>1500){
            int np=20+rndn(60); for(int k=0;k<np;k++){ int p=sol[rndn(nsol)]; if(inSol[p]) doRemove(p); }
            int ns2b=0; for(int i=0;i<nsol;i++){ int p=sol[i]; if(inSol[p]) sol[ns2b++]=p; } nsol=ns2b;
            lastimp=it;
        }
    }
    if(nbest>0) writeSol("/work/solution.txt");
    fprintf(stderr,"final best=%d it=%ld\n",nbest,it);
    return 0;
}

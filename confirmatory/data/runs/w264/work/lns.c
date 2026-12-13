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

static int occ[NC];
static int sol[MAXP], nsol;
static int best[MAXP], nbest;
static int inSol[MAXP];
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
}
static inline int okp(int p){ for(int j=0;j<7;j++) if(occ[pcell[p][j]]) return 0; return 1; }
static inline void place(int p){ for(int j=0;j<7;j++) occ[pcell[p][j]]=p+1; inSol[p]=1; sol[nsol++]=p; }
static inline void unplace(int p){ for(int j=0;j<7;j++) occ[pcell[p][j]]=0; inSol[p]=0; }

static int repbuf[MAXP];
static int repair(int *target, int nt, int *added){
    int na=0; ndead=0;
    while(1){
        int bc=-1,bcnt=1000000;
        for(int i=0;i<nt;i++){
            int c=target[i];
            if(occ[c]) continue;
            int cnt=0;
            int *lst=cpl[c]; int n=ncpl[c];
            for(int j=0;j<n;j++){ if(okp(lst[j])) cnt++; }
            if(cnt<bcnt){ bcnt=cnt; bc=c; if(cnt<=1) break; }
        }
        if(bc<0) break;
        if(bcnt==0){ occ[bc]=-1; deadlist[ndead++]=bc; continue; }
        int cnt=0;
        int *lst=cpl[bc]; int n=ncpl[bc];
        for(int j=0;j<n;j++){ if(okp(lst[j])) repbuf[cnt++]=lst[j]; }
        int p=repbuf[rndn(cnt)];
        place(p); added[na++]=p;
    }
    for(int i=0;i<ndead;i++) occ[deadlist[i]]=0;
    return na;
}

static void writeSol(const char *fn){
    FILE *f=fopen(fn,"w");
    if(!f) return;
    for(int i=0;i<nbest;i++){
        int p=best[i];
        for(int j=0;j<7;j++){ int c=pcell[p][j]; fprintf(f,"%d %d%s",c%N,c/N,(j==6)?"\n":" "); }
    }
    fclose(f);
}

static int oldsol[MAXP];
static int rbuf[MAXP];
static int added[MAXP];
static int target[NC];

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 20.0;
    unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
    rs = seed*2654435761ULL + 88172645463325252ULL;
    build();
    fprintf(stderr,"NP=%d nori=%d\n",NP,nori);
    memset(occ,0,sizeof occ); nsol=0; memset(inSol,0,sizeof inSol);
    {
        int nt=0; for(int c=0;c<NC;c++) target[nt++]=c;
        repair(target,nt,added);
    }
    nbest=nsol; memcpy(best,sol,sizeof(int)*nsol);
    writeSol("/work/solution.txt");
    fprintf(stderr,"init %d\n",nsol);
    clock_t t0=clock();
    long it=0, lastimp=0;
    while(1){
        if((it&31)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
        it++;
        int d = 2 + rndn(4);
        int sd = sol[rndn(nsol)];
        int sx=pcx[sd], sy=pcy[sd];
        int x0=sx-d-3, x1=sx+d+3, y0=sy-d-3, y1=sy+d+3;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>=N)x1=N-1; if(y1>=N)y1=N-1;
        int nold=nsol; memcpy(oldsol,sol,sizeof(int)*nsol);
        int nrf=0;
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){
            int c=y*N+x;
            if(!occ[c]||occ[c]<0) continue;
            int p=occ[c]-1;
            if(!inSol[p]) continue;
            int near=0;
            for(int j=0;j<7;j++){ int px=pcell[p][j]%N, py=pcell[p][j]/N;
                int dx=px-sx; if(dx<0)dx=-dx; int dy=py-sy; if(dy<0)dy=-dy;
                if(dx<=d&&dy<=d){near=1;break;} }
            if(!near) continue;
            for(int j=0;j<7;j++) occ[pcell[p][j]]=0;
            inSol[p]=0; rbuf[nrf++]=p;
        }
        int ns2=0;
        for(int i=0;i<nsol;i++){ int p=sol[i]; if(inSol[p]) sol[ns2++]=p; }
        nsol=ns2;
        int nt=0;
        for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){ int c=y*N+x; if(!occ[c]) target[nt++]=c; }
        int na=repair(target,nt,added);
        int delta = na - nrf;
        int accept;
        if(delta>0) accept=1;
        else if(delta==0) accept = (rndn(100)<70);
        else { double pr=exp((double)delta/0.22); accept = ((double)(rnd()%1000000)/1000000.0 < pr); }
        if(accept){
            if(nsol>nbest){ nbest=nsol; memcpy(best,sol,sizeof(int)*nsol); writeSol("/work/solution.txt"); lastimp=it;
                fprintf(stderr,"it=%ld best=%d\n",it,nbest); }
        } else {
            for(int i=0;i<na;i++) unplace(added[i]);
            for(int i=0;i<nrf;i++){ int p=rbuf[i]; for(int j=0;j<7;j++) occ[pcell[p][j]]=p+1; inSol[p]=1; }
            memcpy(sol,oldsol,sizeof(int)*nold); nsol=nold;
        }
        if(it-lastimp>300000){
            for(int k=0;k<50;k++){ int p=sol[rndn(nsol)]; if(inSol[p]){ for(int j=0;j<7;j++) occ[pcell[p][j]]=0; inSol[p]=0; } }
            int ns2b=0; for(int i=0;i<nsol;i++){ int p=sol[i]; if(inSol[p]) sol[ns2b++]=p; } nsol=ns2b;
            lastimp=it;
        }
    }
    if(nbest>0) writeSol("/work/solution.txt");
    fprintf(stderr,"final best=%d it=%ld\n",nbest,it);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 400

static int nP; static int *pc; static int **cp; static int *cpn;

static int occ[NC];
static int pieces[MAXP][PS];
static int ng;

static int occB[NC];
static int piecesB[MAXP][PS];
static int ngB;

static int occS[NC];
static int piecesS[MAXP][PS];
static int ngS;

static int bestGlobal=-1;
static int bestG[MAXP][PS];
static double t0,tlimit;
static double now(void){return (double)clock()/CLOCKS_PER_SEC-t0;}
static unsigned long rngs=88172645463325252UL;
static unsigned long rnd(void){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static double rndf(void){return (rnd()>>11)*(1.0/9007199254740992.0);}

static int inside[NC], dead[NC];
static int cellsBuf[NC];

static void saveBest(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=0;i<bestGlobal;i++){for(int k=0;k<PS;k++)fprintf(f,"%d %d ",bestG[i][k]%N,bestG[i][k]/N);fprintf(f,"\n");}
    fclose(f);
}
static void snapshotB(void){ memcpy(occB,occ,sizeof(occ)); memcpy(piecesB,pieces,sizeof(pieces)); ngB=ng; }
static void restoreB(void){ memcpy(occ,occB,sizeof(occ)); memcpy(pieces,piecesB,sizeof(pieces)); ng=ngB; }
static void snapshotS(void){ memcpy(occS,occ,sizeof(occ)); memcpy(piecesS,pieces,sizeof(pieces)); ngS=ng; }
static void restoreS(void){ memcpy(occ,occS,sizeof(occ)); memcpy(pieces,piecesS,sizeof(pieces)); ng=ngS; }

static void addPiece(int p){ int *d=pc+p*PS; for(int k=0;k<PS;k++){occ[d[k]]=1;pieces[ng][k]=d[k];} ng++; }

static int fillRect(int x0,int y0,int x1,int y1){
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N-1)x1=N-1; if(y1>N-1)y1=N-1;
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){inside[y*N+x]=1;dead[y*N+x]=0;}
    int nc=0;
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++){int c=y*N+x; if(!occ[c])cellsBuf[nc++]=c;}
    int placed=0;
    for(;;){
        int bestc=-1,bv=1<<30;
        for(int i=0;i<nc;i++){ int c=cellsBuf[i];
            if(occ[c]||dead[c])continue;
            int v=0;
            for(int j=0;j<cpn[c];j++){ int q=cp[c][j]; int *d=pc+q*PS; int ok=1;
                for(int k=0;k<PS;k++){int cc=d[k]; if(occ[cc]||!inside[cc]){ok=0;break;}}
                if(ok)v++; }
            if(v<bv){bv=v;bestc=c; if(v==0)break;} }
        if(bestc<0)break;
        if(bv==0){dead[bestc]=1;continue;}
        int list[64],ln=0;
        for(int j=0;j<cpn[bestc];j++){ int q=cp[bestc][j]; int *d=pc+q*PS; int ok=1;
            for(int k=0;k<PS;k++){int cc=d[k]; if(occ[cc]||!inside[cc]){ok=0;break;}}
            if(ok)list[ln++]=q; }
        addPiece(list[rnd()%ln]); placed++;
    }
    for(int y=y0;y<=y1;y++)for(int x=x0;x<=x1;x++)inside[y*N+x]=0;
    return placed;
}

int main(int argc,char**argv){
    tlimit=argc>1?atof(argv[1]):30.0; t0=(double)clock()/CLOCKS_PER_SEC;
    rngs=argc>2?(unsigned long)atol(argv[2])*2654435761UL+1:12345;

    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][PS][2]; int no=0; int cur[PS][2],tmp[PS][2];
    for(int i=0;i<PS;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(cur));
        for(int m=0;m<2;m++){ int s[PS][2];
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
    for(int o=0;o<no;o++){ int mx=0,my=0;
        for(int i=0;i<PS;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
        for(int dy=0;dy+my<N;dy++)for(int dx=0;dx+mx<N;dx++){
            for(int i=0;i<PS;i++){int x=ori[o][i][0]+dx,y=ori[o][i][1]+dy;pc[nP*PS+i]=y*N+x;}
            nP++; } }
    cpn=calloc(NC,sizeof(int));
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++)cpn[pc[p*PS+i]]++;
    cp=malloc(sizeof(int*)*NC); int *fl=calloc(NC,sizeof(int));
    for(int c=0;c<NC;c++)cp[c]=malloc(sizeof(int)*cpn[c]);
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++){int c=pc[p*PS+i];cp[c][fl[c]++]=p;}

    /* initial greedy with restarts */
    int bestInit=0;
    for(int t=0;t<60;t++){
        ng=0; memset(occ,0,sizeof(occ));
        fillRect(0,0,N-1,N-1);
        if(ng>bestInit){ bestInit=ng; memcpy(piecesB,pieces,sizeof(pieces)); }
    }
    memcpy(pieces,piecesB,sizeof(pieces)); ng=bestInit;
    memset(occ,0,sizeof(occ));
    for(int i=0;i<ng;i++)for(int k=0;k<PS;k++)occ[pieces[i][k]]=1;
    bestGlobal=ng; memcpy(bestG,pieces,sizeof(pieces)); saveBest();
    fprintf(stderr,"init %d t=%.2f\n",bestGlobal,now());

    long iters=0, acc=0;
    while(now()<tlimit){
        iters++;
        snapshotB();
        int type = (rnd()&1);
        int x0,x1,y0,y1;
        if(type==0){
            int s = 8 + (int)(rnd()%7);
            int cx=(int)(rnd()%N), cy=(int)(rnd()%N);
            x0=cx-s;x1=cx+s;y0=cy-s;y1=cy+s;
        } else {
            /* hole-directed */
            int holes[NC],nh=0;
            for(int i=0;i<NC;i++) if(!occ[i]) holes[nh++]=i;
            if(nh==0) continue;
            int u=holes[rnd()%nh];
            int s = 5 + (int)(rnd()%6);
            int cx=u%N, cy=u/N;
            x0=cx-s;x1=cx+s;y0=cy-s;y1=cy+s;
        }
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N-1)x1=N-1; if(y1>N-1)y1=N-1;
        /* remove pieces intersecting rect */
        int rem=0;
        for(int i=0;i<ng;){ int hit=0;
            for(int k=0;k<PS;k++){int c=pieces[i][k];int x=c%N,y=c/N; if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;}}
            if(hit){ ng--; memcpy(pieces[i],pieces[ng],PS*sizeof(int)); for(int k=0;k<PS;k++)occ[pieces[ng][k]]=0; rem++; }
            else i++; }
        fillRect(x0-3,y0-3,x1+3,y1+3);
        if(ng>bestGlobal){ bestGlobal=ng; memcpy(bestG,pieces,sizeof(pieces)); saveBest(); fprintf(stderr,"BEST %d t=%.2f it=%ld\n",bestGlobal,now(),iters); }
        else if(ng<bestGlobal){ /* compare to current best-state B */ }
        if(ng>=ngB){ acc++; }
        else { if(rndf()<0.02 && ng>=ngB-2){ acc++; } else restoreB(); }
    }
    fprintf(stderr,"iters=%ld acc=%ld best=%d\n",iters,acc,bestGlobal);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 400

static int nP;
static int *pc;
static int **cp;
static int *cpn;

static int occ[NC];
static int pieceCells[MAXP][PS];
static int ng;
static int bestGlobal=-1;
static int bestG[MAXP][PS];
static double t0, tlimit;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC - t0; }
static unsigned long rngs=88172645463325252UL;
static unsigned long rnd(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static double rndf(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static int inside[NC];
static int dead[NC];
static int cellsBuf[NC];

static int feasible(int p){
    int *d=pc+p*PS;
    for(int k=0;k<PS;k++) if(occ[d[k]]) return 0;
    return 1;
}
static void addPiece(int p){ int *d=pc+p*PS; for(int k=0;k<PS;k++){occ[d[k]]=1; pieceCells[ng][k]=d[k];} ng++; }
static void delPiece(int i){ for(int k=0;k<PS;k++) occ[pieceCells[i][k]]=0;
    ng--; memcpy(pieceCells[i],pieceCells[ng],PS*sizeof(int)); }

static void saveBest(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=0;i<bestGlobal;i++){
        for(int k=0;k<PS;k++) fprintf(f,"%d %d ", bestG[i][k]%N, bestG[i][k]/N);
        fprintf(f,"\n");
    }
    fclose(f);
}

/* fill rectangle: returns number of pieces placed into it */
static int fillRect(int x0,int y0,int x1,int y1){
    /* cells inside rect marked inside; pieces intersecting rect removed by caller */
    for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++){ inside[y*N+x]=1; dead[y*N+x]=0; }
    int placed=0;
    int *cells=cellsBuf, nc=0;
    for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++) if(!occ[y*N+x]) cells[nc++]=y*N+x;
    /* greedy: repeatedly pick empty cell with fewest feasible placements fully inside rect */
    int changed=1;
    while(changed){
        changed=0;
        int bestc=-1, bv=1<<30;
        for(int i=0;i<nc;i++){
            int c=cells[i];
            if(occ[c]||dead[c]) continue;
            int v=0;
            for(int j=0;j<cpn[c];j++){
                int q=cp[c][j]; int *d=pc+q*PS;
                int ok=1;
                for(int k=0;k<PS;k++){ int cc=d[k]; if(occ[cc]||!inside[cc]){ok=0;break;} }
                if(ok) v++;
            }
            if(v<bv){ bv=v; bestc=c; if(v==0) break; }
        }
        if(bestc<0) break;
        if(bv==0){ dead[bestc]=1; changed=1; continue; }
        /* choose random feasible placement */
        int list[64], ln=0;
        for(int j=0;j<cpn[bestc];j++){
            int q=cp[bestc][j]; int *d=pc+q*PS;
            int ok=1;
            for(int k=0;k<PS;k++){ int cc=d[k]; if(occ[cc]||!inside[cc]){ok=0;break;} }
            if(ok) list[ln++]=q;
        }
        int p=list[rnd()%ln];
        addPiece(p); placed++; changed=1;
    }
    for(int y=y0;y<=y1;y++) for(int x=x0;x<=x1;x++) inside[y*N+x]=0;
    return placed;
}

static int uncovered(void){
    int u=0; for(int i=0;i<NC;i++) if(!occ[i]) u++;
    return u;
}

int main(int argc,char**argv){
    tlimit = argc>1?atof(argv[1]):30.0; t0=(double)clock()/CLOCKS_PER_SEC;
    rngs = argc>2?(unsigned long)atol(argv[2])*2654435761UL+1:12345;
    int minR = argc>3?atoi(argv[3]):4;
    int maxR = argc>4?atoi(argv[4]):9;
    double accEq = argc>5?atof(argv[5]):0.5;

    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][PS][2]; int no=0;
    int cur[PS][2], tmp[PS][2];
    for(int i=0;i<PS;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(cur));
        for(int m=0;m<2;m++){
            int s[PS][2];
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
    for(int o=0;o<no;o++){
        int mx=0,my=0;
        for(int i=0;i<PS;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
        for(int dy=0;dy+my<N;dy++)for(int dx=0;dx+mx<N;dx++){
            for(int i=0;i<PS;i++){int x=ori[o][i][0]+dx,y=ori[o][i][1]+dy;pc[nP*PS+i]=y*N+x;}
            nP++;
        }
    }
    cpn=calloc(NC,sizeof(int));
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++)cpn[pc[p*PS+i]]++;
    cp=malloc(sizeof(int*)*NC);
    int *fillc=calloc(NC,sizeof(int));
    for(int c=0;c<NC;c++)cp[c]=malloc(sizeof(int)*cpn[c]);
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++){int c=pc[p*PS+i];cp[c][fillc[c]++]=p;}

    /* initial full-board greedy */
    ng=0; memset(occ,0,sizeof(occ));
    fillRect(0,0,N-1,N-1);
    bestGlobal=ng; memcpy(bestG,pieceCells,sizeof(pieceCells));
    fprintf(stderr,"init %d\n",ng); saveBest();

    long iters=0;
    while(now()<tlimit){
        iters++;
        int r = minR + (int)(rnd()%(unsigned)(maxR-minR+1));
        int cx = (int)(rnd()%N), cy=(int)(rnd()%N);
        int x0=cx-r, x1=cx+r, y0=cy-r, y1=cy+r;
        if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N-1)x1=N-1; if(y1>N-1)y1=N-1;
        /* remove pieces intersecting rect */
        int removed=0;
        for(int i=0;i<ng;){
            int hit=0;
            for(int k=0;k<PS;k++){ int c=pieceCells[i][k]; int x=c%N,y=c/N; if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;} }
            if(hit){ delPiece(i); removed++; }
            else i++;
        }
        int got = fillRect(x0,y0,x1,y1);
        int total=ng;
        if(total>bestGlobal){ bestGlobal=total; memcpy(bestG,pieceCells,sizeof(pieceCells)); saveBest(); fprintf(stderr,"BEST %d t=%.2f\n",bestGlobal,now()); }
        else if(total<bestGlobal-0){
            /* reject unless lucky */
            if(rndf()>0.001){
                /* restore: remove pieces added in rect and re-add removed ones -> simplest: reload best */
                ng=0; memset(occ,0,sizeof(occ));
                for(int i=0;i<bestGlobal;i++){ memcpy(pieceCells[ng],bestG[i],PS*sizeof(int)); for(int k=0;k<PS;k++) occ[bestG[i][k]]=1; ng++; }
            }
        }
    }
    fprintf(stderr,"iters=%ld best=%d\n",iters,bestGlobal);
    return 0;
}

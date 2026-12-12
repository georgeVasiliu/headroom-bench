#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int N=47,M=47,NN=2209;
static int base[8][7][2]; static int norient;
static int PLN; static int (*PL)[7][2];
static int *cellHead,*nextPl,*plOfEntry;
static unsigned char occ[4096];
static int cellPiece[4096];
static unsigned char used[200000];
static int solCnt=0;
static unsigned long long rng=88172645463325252ULL;
static inline unsigned long long xr(){rng^=rng<<13;rng^=rng>>7;rng^=rng<<17;return rng;}
static unsigned long long rnd(unsigned long long n){return xr()%n;}

/* region */
static unsigned char reg[4096];
static int regCells[4096]; static int nreg;
static int firstIdx;
static int curBest; static int curBestList[4096]; static int curCnt;
static int bestGlobal=0;
static long long nodes,nodeLimit; static int aborted;
static int regPlaceOK[200000]; /* whether placement fully inside region - computed lazily */

static int dfsMax(void){
    if(aborted)return 0;
    nodes++;
    if(nodes>nodeLimit){aborted=1;return 0;}
    int c=-1;
    for(int i=firstIdx;i<nreg;i++){int cc=regCells[i]; if(occ[cc]==0){c=cc;break;}}
    if(c<0){ if(curCnt>curBest){curBest=curCnt; memcpy(curBestList,regCells,4*nreg);/*not needed*/ } return 1;}
    /* bound */
    int freec=0; for(int i=0;i<nreg;i++) if(occ[regCells[i]]==0) freec++;
    if(curCnt+freec/7<=curBest) return 0;
    for(int e=cellHead[c];e>=0;e=nextPl[e]){
        int p=plOfEntry[e];
        int ok=1;
        for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(!reg[cc]||occ[cc]){ok=0;break;}}
        if(!ok)continue;
        for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=2;}
        curCnt++;
        int oldFirst=firstIdx;
        while(firstIdx<nreg&&occ[regCells[firstIdx]])firstIdx++;
        dfsMax();
        firstIdx=oldFirst;
        curCnt--;
        for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=0;}
        if(aborted)return 0;
    }
    /* hole: leave c unfilled */
    occ[c]=3;
    {int oldFirst=firstIdx; while(firstIdx<nreg&&occ[regCells[firstIdx]])firstIdx++; dfsMax(); firstIdx=oldFirst;}
    occ[c]=0;
    return 0;
}

static int solList[4096];
static int removed[4096]; static int nremoved;

int main(int argc,char**argv){
    int iters=atoi(argv[1]); rng=atoll(argv[2])|1; nodeLimit=atoll(argv[3]);
    int minSide=atoi(argv[4]), maxSide=atoi(argv[5]);
    int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int cur[7][2]; memcpy(cur,P,sizeof P); int cnt=0;
    for(int r=0;r<4;r++){
        for(int f2=0;f2<2;f2++){
            int mx=999,my=999; int tmp[7][2];
            for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1]; if(f2)x=-x; tmp[i][0]=x; tmp[i][1]=y; if(x<mx)mx=x; if(y<my)my=y;}
            for(int i=0;i<7;i++){tmp[i][0]-=mx;tmp[i][1]-=my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(tmp[j][0]<tmp[i][0]||(tmp[j][0]==tmp[i][0]&&tmp[j][1]<tmp[i][1])){int a=tmp[i][0],b=tmp[i][1];tmp[i][0]=tmp[j][0];tmp[i][1]=tmp[j][1];tmp[j][0]=a;tmp[j][1]=b;}
            int found=0;
            for(int o=0;o<cnt;o++){int s=1;for(int i=0;i<7;i++)if(base[o][i][0]!=tmp[i][0]||base[o][i][1]!=tmp[i][1]){s=0;break;} if(s){found=1;break;}}
            if(!found){for(int i=0;i<7;i++){base[cnt][i][0]=tmp[i][0];base[cnt][i][1]=tmp[i][1];}cnt++;}
        }
        int nx[7][2]; for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];} memcpy(cur,nx,sizeof cur);
    }
    norient=cnt;
    PL=malloc(sizeof(int)*8*4096*7*2); PLN=0;
    for(int o=0;o<norient;o++){
        int w=0,h=0;
        for(int i=0;i<7;i++){if(base[o][i][0]+1>w)w=base[o][i][0]+1; if(base[o][i][1]+1>h)h=base[o][i][1]+1;}
        for(int ty=0;ty+h<=M;ty++)for(int tx=0;tx+w<=N;tx++){
            for(int i=0;i<7;i++){PL[PLN][i][0]=tx+base[o][i][0];PL[PLN][i][1]=ty+base[o][i][1];}
            PLN++;
        }
    }
    cellHead=malloc(4*NN); nextPl=malloc(4*PLN*7); plOfEntry=malloc(4*PLN*7);
    for(int i=0;i<NN;i++)cellHead[i]=-1;
    int ne=0;
    for(int p=0;p<PLN;p++)for(int k=0;k<7;k++){int c=PL[p][k][1]*N+PL[p][k][0];plOfEntry[ne]=p;nextPl[ne]=cellHead[c];cellHead[c]=ne++;}
    memset(occ,0,NN); memset(used,0,PLN); memset(cellPiece,0,sizeof cellPiece);
    /* initial greedy: first-free-cell random placement */
    for(int it=0;it<200;it++){
        memset(occ,0,NN);memset(used,0,PLN);solCnt=0;
        int done=0;
        while(!done){
            int c=-1;
            for(int i=0;i<NN;i++) if(!occ[i]){c=i;break;}
            if(c<0)break;
            /* gather candidates */
            int cand[512],nc=0;
            for(int e=cellHead[c];e>=0&&nc<512;e=nextPl[e]){
                int p=plOfEntry[e];int ok=1;
                for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(occ[cc]){ok=0;break;}}
                if(ok)cand[nc++]=p;
            }
            if(nc==0){occ[c]=4;continue;}
            int p=cand[rnd(nc)];
            for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=1;
            used[p]=1;solCnt++;
        }
        if(solCnt>bestGlobal){bestGlobal=solCnt;fprintf(stderr,"greedy %d\n",bestGlobal);}
    }
    fprintf(stderr,"initial %d\n",bestGlobal);
    /* rebuild occ/used from best? we only keep last; instead rerun best greedy deterministically? simpler: keep current */
    /* main LNS */
    long long totNodes=0;
    for(int it=0;it<iters;it++){
        int s=minSide+(int)rnd(maxSide-minSide+1);
        int x0=(int)rnd(N-s+1), y0=(int)rnd(M-s+1);
        /* collect region */
        nreg=0; nremoved=0;
        for(int y=y0;y<y0+s;y++)for(int x=x0;x<x0+s;x++){
            int c=y*N+x;
            if(occ[c]==1){
                int p=cellPiece[c];
                /* remove piece p */
                for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=0;cellPiece[cc]=0;}
                used[p]=0; solCnt--;
                removed[nremoved++]=p;
                for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(!reg[cc]){reg[cc]=1;regCells[nreg++]=cc;}}
            } else if(occ[c]==0){ if(!reg[c]){reg[c]=1;regCells[nreg++]=c;} }
        }
        /* also cells freed by removal already added; but note some removed piece cells may be occ==0 now and in reg */
        /* ensure all reg cells free */
        curBest=0;curCnt=0;firstIdx=0;nodes=0;aborted=0;
        /* simple: also compute initial best = nremoved? use curBest=0 and let search find; but we must restore best config */
        int bestFound=0; int bestPlacements[4096];
        /* we do the search storing best via curBest/curBestList of placements -> need separate tracking */
        /* implement inline: use recursion with explicit list */
        /* To keep it simple: rerun search after */
        /* ---- actual search ---- */
        /* use global arrays */
        extern int (*solStore)[7][2];
        /* placeholder */
        /* We'll call a function below */
        /* fallback: greedy fill */
        int added=0;
        int order[4096]; for(int i=0;i<nreg;i++)order[i]=i;
        for(int i=nreg-1;i>0;i--){int j=(int)rnd(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
        /* simple greedy: repeatedly pick first free region cell */
        int changed=1;
        while(changed){
            changed=0;
            for(int i=0;i<nreg;i++){
                int c=regCells[i]; if(occ[c])continue;
                int cand[512],nc=0;
                for(int e=cellHead[c];e>=0&&nc<512;e=nextPl[e]){
                    int p=plOfEntry[e];int ok=1;
                    for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0]; if(!reg[cc]||occ[cc]){ok=0;break;}}
                    if(ok)cand[nc++]=p;
                }
                if(nc==0){occ[c]=5;changed=1;continue;}
                int p=cand[rnd(nc)];
                for(int k=0;k<7;k++)occ[PL[p][k][1]*N+PL[p][k][0]]=1;
                used[p]=1;cellPieceSet(p); solCnt++; added++;
                changed=1;
            }
        }
        /* count */
        if(added<nremoved){
            /* revert */
            for(int i=0;i<nreg;i++){int c=regCells[i]; occ[c]=0; cellPiece[c]=0; reg[c]=0;}
            for(int i=0;i<nremoved;i++){int p=removed[i]; for(int k=0;k<7;k++){int cc=PL[p][k][1]*N+PL[p][k][0];occ[cc]=1;cellPiece[cc]=p;} used[p]=1;solCnt++;}
            /* need also to unmark used for pieces added */
        } else {
            for(int i=0;i<nreg;i++) reg[regCells[i]]=0;
            if(solCnt>bestGlobal){bestGlobal=solCnt;fprintf(stderr,"it %d best %d\n",it,bestGlobal);
                FILE*f=fopen("best_lns.txt","w");
                for(int p=0;p<PLN;p++) if(used[p]){for(int k=0;k<7;k++)fprintf(f,"%d %d ",PL[p][k][0],PL[p][k][1]);fprintf(f,"\n");}
                fclose(f);}
        }
    }
    printf("%d\n",bestGlobal);
    return 0;
}

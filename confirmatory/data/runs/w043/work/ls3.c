#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define PS 7
#define MAXP 400

static int nP; static int *pc; static int **cp; static int *cpn;
static int *pbb; /* nP*4: minx,maxx,miny,maxy */

static int occ[NC];
static int pieces[MAXP][PS];
static int ng;
static int occB[NC]; static int piecesB[MAXP][PS]; static int ngB;

static int bestGlobal=-1; static int bestG[MAXP][PS];
static double t0,tlimit;
static double now(void){return (double)clock()/CLOCKS_PER_SEC-t0;}
static unsigned long rngs=88172645463325252UL;
static unsigned long rnd(void){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static double rndf(void){return (rnd()>>11)*(1.0/9007199254740992.0);}

/* local DFS state */
static int rx0,ry0,rx1,ry1;
static int lcov[NC];
static int cnt[NC];
static int lchosen[MAXP];
static int nl, R;
static int threshold;
static int foundSol;
static int solList[MAXP]; static int solN;
static int bestL; static int bestLList[MAXP];
static long nodes, nodeBudget;
static int regCells[NC]; static int nReg;
static int stopFlag;

static void saveBest(void){
    FILE *f=fopen("/work/best.txt","w");
    for(int i=0;i<bestGlobal;i++){for(int k=0;k<PS;k++)fprintf(f,"%d %d ",bestG[i][k]%N,bestG[i][k]/N);fprintf(f,"\n");}
    fclose(f);
}
static void snapshotB(void){memcpy(occB,occ,sizeof(occ));memcpy(piecesB,pieces,sizeof(pieces));ngB=ng;}
static void restoreB(void){memcpy(occ,occB,sizeof(occ));memcpy(pieces,piecesB,sizeof(pieces));ng=ngB;}

static inline int inR(int c){int x=c%N,y=c/N;return x>=rx0&&x<=rx1&&y>=ry0&&y<=ry1;}
static inline int bbIn(int p){int *b=pbb+p*4;return b[0]>=rx0&&b[1]<=rx1&&b[2]>=ry0&&b[3]<=ry1;}

static void decCnt(int p,int sgn){
    int *d=pc+p*PS;
    for(int k=0;k<PS;k++){
        int c=d[k];
        for(int j=0;j<cpn[c];j++){
            int q=cp[c][j];
            if(!bbIn(q)) continue;
            int *e=pc+q*PS;
            for(int m=0;m<PS;m++) cnt[e[m]]+=sgn;
        }
    }
}

static void ldfs(int holesLeft){
    if(foundSol||stopFlag) return;
    if(++nodes>nodeBudget){stopFlag=1;return;}
    int cell=-1,bv=1<<30;
    for(int i=0;i<nReg;i++){
        int c=regCells[i];
        if(lcov[c]) continue;
        if(cnt[c]<bv){bv=cnt[c];cell=c;if(bv==0)break;}
    }
    if(cell<0){
        if(nl>=threshold && !foundSol){foundSol=1;solN=nl;memcpy(solList,lchosen,nl*sizeof(int));}
        return;
    }
    if(nl>bestL){bestL=nl;memcpy(bestLList,lchosen,nl*sizeof(int));}
    if(nl + R/PS < threshold) return;
    if(bv==0){
        if(holesLeft>0){
            lcov[cell]=1;R--;
            for(int j=0;j<cpn[cell];j++){int q=cp[cell][j];if(!bbIn(q))continue;int *e=pc+q*PS;for(int m=0;m<PS;m++)cnt[e[m]]--;}
            ldfs(holesLeft-1);
            for(int j=0;j<cpn[cell];j++){int q=cp[cell][j];if(!bbIn(q))continue;int *e=pc+q*PS;for(int m=0;m<PS;m++)cnt[e[m]]++;}
            R++;lcov[cell]=0;
        }
        return;
    }
    int list[64],ln=0;
    for(int j=0;j<cpn[cell];j++){int q=cp[cell][j];int *e=pc+q*PS;int ok=1;
        for(int k=0;k<PS;k++) if(lcov[e[k]]){ok=0;break;}
        if(ok)list[ln++]=q;}
    if(ln==0) return;
    for(int i=ln-1;i>0;i--){int k=rnd()%(i+1);int t=list[i];list[i]=list[k];list[k]=t;}
    for(int i=0;i<ln;i++){
        int p=list[i];int *e=pc+p*PS;
        for(int k=0;k<PS;k++) lcov[e[k]]=1;
        R-=PS;
        decCnt(p,-1);
        lchosen[nl++]=p;
        ldfs(holesLeft);
        nl--;
        decCnt(p,+1);
        R+=PS;
        for(int k=0;k<PS;k++) lcov[e[k]]=0;
        if(foundSol||stopFlag) return;
    }
}

/* set up local state for region rect; remove pieces intersecting removal rect */
static int setupMove(int x0,int y0,int x1,int y1,int ex){
    rx0=x0-ex; ry0=y0-ex; rx1=x1+ex; ry1=y1+ex;
    if(rx0<0)rx0=0; if(ry0<0)ry0=0; if(rx1>N-1)rx1=N-1; if(ry1>N-1)ry1=N-1;
    for(int i=0;i<NC;i++) lcov[i]=1;
    nReg=0;
    for(int y=ry0;y<=ry1;y++)for(int x=rx0;x<=rx1;x++){lcov[y*N+x]=0;regCells[nReg++]=y*N+x;}
    int removed=0;
    for(int i=0;i<ng;){
        int hit=0;
        for(int k=0;k<PS;k++){int c=pieces[i][k];int x=c%N,y=c/N;if(x>=x0&&x<=x1&&y>=y0&&y<=y1){hit=1;break;}}
        if(hit){ng--;memcpy(pieces[i],pieces[ng],PS*sizeof(int));for(int k=0;k<PS;k++)occ[pieces[ng][k]]=0;removed++;}
        else i++;
    }
    for(int i=0;i<ng;i++) for(int k=0;k<PS;k++) lcov[pieces[i][k]]=1;
    R=0;
    for(int y=ry0;y<=ry1;y++)for(int x=rx0;x<=rx1;x++) if(!lcov[y*N+x]) R++;
    for(int i=0;i<NC;i++) cnt[i]=0;
    for(int y=ry0;y<=ry1;y++)for(int x=rx0;x<=rx1;x++){
        int c=y*N+x; if(lcov[c]) continue;
        int v=0;
        for(int j=0;j<cpn[c];j++){int q=cp[c][j];if(!bbIn(q))continue;int *e=pc+q*PS;int ok=1;
            for(int k=0;k<PS;k++) if(lcov[e[k]]){ok=0;break;}
            if(ok)v++;}
        cnt[c]=v;
    }
    nl=0;nodes=0;foundSol=0;stopFlag=0;bestL=0;
    return removed;
}

int main(int argc,char**argv){
    tlimit=argc>1?atof(argv[1]):30.0; t0=(double)clock()/CLOCKS_PER_SEC;
    rngs=argc>2?(unsigned long)atol(argv[2])*2654435761UL+1:12345;
    long budget=argc>3?atol(argv[3]):3000;
    int smin=argc>4?atoi(argv[4]):5;
    int smax=argc>5?atoi(argv[5]):7;
    int ex=argc>6?atoi(argv[6]):3;

    int P0[PS][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
    int ori[8][PS][2]; int no=0; int cur[PS][2],tmp[PS][2];
    for(int i=0;i<PS;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
    for(int r=0;r<4;r++){
        for(int i=0;i<PS;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
        memcpy(cur,tmp,sizeof(cur));
        for(int m=0;m<2;m++){int s[PS][2];
            for(int i=0;i<PS;i++){s[i][0]=m?-cur[i][0]:cur[i][0];s[i][1]=cur[i][1];}
            int mnx=99,mny=99;
            for(int i=0;i<PS;i++){if(s[i][0]<mnx)mnx=s[i][0];if(s[i][1]<mny)mny=s[i][1];}
            for(int i=0;i<PS;i++){s[i][0]-=mnx;s[i][1]-=mny;}
            int dup=0;
            for(int o=0;o<no;o++){int same=1;
                for(int i=0;i<PS;i++){int f=0;for(int j=0;j<PS;j++) if(ori[o][j][0]==s[i][0]&&ori[o][j][1]==s[i][1]){f=1;break;}if(!f){same=0;break;}}
                if(same){dup=1;break;}}
            if(!dup){for(int i=0;i<PS;i++){ori[no][i][0]=s[i][0];ori[no][i][1]=s[i][1];}no++;}
        }
    }
    int cap=30000;
    pc=malloc(sizeof(int)*cap*PS); nP=0;
    pbb=malloc(sizeof(int)*cap*4);
    for(int o=0;o<no;o++){int mx=0,my=0;
        for(int i=0;i<PS;i++){if(ori[o][i][0]>mx)mx=ori[o][i][0];if(ori[o][i][1]>my)my=ori[o][i][1];}
        for(int dy=0;dy+my<N;dy++)for(int dx=0;dx+mx<N;dx++){
            for(int i=0;i<PS;i++){int x=ori[o][i][0]+dx,y=ori[o][i][1]+dy;pc[nP*PS+i]=y*N+x;}
            pbb[nP*4+0]=dx;pbb[nP*4+1]=dx+mx;pbb[nP*4+2]=dy;pbb[nP*4+3]=dy+my;
            nP++;}}
    cpn=calloc(NC,sizeof(int));
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++)cpn[pc[p*PS+i]]++;
    cp=malloc(sizeof(int*)*NC); int *fl=calloc(NC,sizeof(int));
    for(int c=0;c<NC;c++)cp[c]=malloc(sizeof(int)*cpn[c]);
    for(int p=0;p<nP;p++)for(int i=0;i<PS;i++){int c=pc[p*PS+i];cp[c][fl[c]++]=p;}

    ng=0; memset(occ,0,sizeof(occ));
    if(argc>7){
        FILE *fp=fopen(argv[7],"r");
        if(fp){
            int v[14];
            while(1){
                int got=0;
                for(int i=0;i<14;i++){ if(fscanf(fp,"%d",&v[i])!=1){got=1;break;} }
                if(got) break;
                for(int k=0;k<PS;k++){ int c=v[2*k+1]*N+v[2*k]; pieces[ng][k]=c; occ[c]=1; }
                ng++;
            }
            fclose(fp);
            fprintf(stderr,"loaded %d pieces from %s\n",ng,argv[7]);
        }
    }
    if(ng==0){
    int removed=setupMove(0,0,N-1,N-1,0);
    threshold=0; nodeBudget=3000000;
    ldfs(60);
    if(foundSol){ for(int i=0;i<solN;i++){int p=solList[i];for(int k=0;k<PS;k++){occ[pc[p*PS+k]]=1;pieces[ng][k]=pc[p*PS+k];}ng++;} }
    else { for(int i=0;i<bestL;i++){int p=bestLList[i];for(int k=0;k<PS;k++){occ[pc[p*PS+k]]=1;pieces[ng][k]=pc[p*PS+k];}ng++;} }
    }
    bestGlobal=ng;memcpy(bestG,pieces,sizeof(pieces));saveBest();
    fprintf(stderr,"init %d t=%.2f nodes=%ld\n",bestGlobal,now(),nodes);

    long iters=0,acc=0;
    nodeBudget=budget;
    while(now()<tlimit){
        iters++;
        snapshotB();
        int type=(rnd()&1);
        int x0,x1,y0,y1;
        if(type==0){
            int s=smin+(int)(rnd()%(unsigned)(smax-smin+1));
            int cx=(int)(rnd()%N),cy=(int)(rnd()%N);
            x0=cx-s;x1=cx+s;y0=cy-s;y1=cy+s;
        } else {
            int u=-1;int tries=0;
            do{ int c=(int)(rnd()%NC); if(!occ[c]){u=c;break;} tries++; }while(tries<200);
            if(u<0) u=(int)(rnd()%NC);
            int s=smin+(int)(rnd()%(unsigned)(smax-smin+1));
            x0=u%N-s;x1=u%N+s;y0=u/N-s;y1=u/N+s;
        }
        if(x0<0)x0=0;if(y0<0)y0=0;if(x1>N-1)x1=N-1;if(y1>N-1)y1=N-1;
        int rem=setupMove(x0,y0,x1,y1,ex);
        threshold=rem;
        ldfs(60);
        int added=-1;
        if(foundSol){
            for(int i=0;i<solN;i++){int p=solList[i];for(int k=0;k<PS;k++){occ[pc[p*PS+k]]=1;pieces[ng][k]=pc[p*PS+k];}ng++;}
            added=solN;
        } else {
            /* fall back to best partial */
            for(int i=0;i<bestL;i++){int p=bestLList[i];for(int k=0;k<PS;k++){occ[pc[p*PS+k]]=1;pieces[ng][k]=pc[p*PS+k];}ng++;}
            added=bestL;
        }
        if(ng>bestGlobal){bestGlobal=ng;memcpy(bestG,pieces,sizeof(pieces));saveBest();fprintf(stderr,"BEST %d t=%.2f it=%ld\n",bestGlobal,now(),iters);}
        if(ng>=ngB) acc++;
        else { if(rndf()<0.05&&ng>=ngB-1) acc++; else restoreB(); }
    }
    fprintf(stderr,"iters=%ld acc=%ld best=%d\n",iters,acc,bestGlobal);
    return 0;
}

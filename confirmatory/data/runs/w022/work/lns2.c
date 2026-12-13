#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned long long u64;
#define W 47
#define H 47
#define NC (W*H)
static const int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int S[8][7][2]; static int nS;
static int pl[20000][7];
static int npl;
static int *byCell[NC]; static int cntBC[NC];
static unsigned char grid[NC];
static int pieces[600]; static int np;
static int bestCount=0; static int bestPl[600]; static int bestN;

static void buildShapes(void){
    int seen[8][7][2]; int ns=0;
    int cur[7][2]; memcpy(cur,P,sizeof(P));
    for(int t=0;t<4;t++){
        int nx[7][2];
        for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
        memcpy(cur,nx,sizeof(nx));
        for(int refl=0;refl<2;refl++){
            int c2[7][2];
            for(int i=0;i<7;i++){c2[i][0]= refl? -cur[i][0] : cur[i][0]; c2[i][1]=cur[i][1];}
            int mx=100,my=100;
            for(int i=0;i<7;i++){if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1];}
            int cand[7][2];
            for(int i=0;i<7;i++){cand[i][0]=c2[i][0]-mx;cand[i][1]=c2[i][1]-my;}
            for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)
                if(cand[j][0]<cand[i][0]||(cand[j][0]==cand[i][0]&&cand[j][1]<cand[i][1])){
                    int a=cand[i][0],b=cand[i][1];cand[i][0]=cand[j][0];cand[i][1]=cand[j][1];cand[j][0]=a;cand[j][1]=b;}
            int dup=0;
            for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=cand[i][0]||seen[s][i][1]!=cand[i][1]){eq=0;break;}if(eq){dup=1;break;}}
            if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=cand[i][0];seen[ns][i][1]=cand[i][1];}ns++;}
        }
    }
    nS=ns;
    for(int s=0;s<ns;s++)for(int i=0;i<7;i++){S[s][i][0]=seen[s][i][0];S[s][i][1]=seen[s][i][1];}
}
static void genPl(void){
    npl=0;
    for(int s=0;s<nS;s++){
        int wmax=0,hmax=0;
        for(int i=0;i<7;i++){if(S[s][i][0]>wmax)wmax=S[s][i][0];if(S[s][i][1]>hmax)hmax=S[s][i][1];}
        for(int ox=0;ox+wmax<W;ox++)for(int oy=0;oy+hmax<H;oy++){
            for(int i=0;i<7;i++) pl[npl][i]=(oy+S[s][i][1])*W+(ox+S[s][i][0]);
            npl++;
        }
    }
    for(int c=0;c<NC;c++)cntBC[c]=0;
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)cntBC[pl[p][i]]++;
    for(int c=0;c<NC;c++)byCell[c]=malloc(sizeof(int)*(cntBC[c]+1));
    for(int c=0;c<NC;c++)cntBC[c]=0;
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++)byCell[pl[p][i]][cntBC[pl[p][i]]++]=p;
}
static void saveBest(void){
    if(bestN<=0) return;
    FILE*f=fopen("lns_best.txt","w");
    for(int i=0;i<bestN;i++){
        int p=bestPl[i];
        for(int k=0;k<7;k++){ if(k)fprintf(f," "); fprintf(f,"%d %d",pl[p][k]%W,pl[p][k]/W); }
        fprintf(f,"\n");
    }
    fclose(f);
}
static void recordIfBest(void){
    if(np>bestCount){bestCount=np;bestN=np;memcpy(bestPl,pieces,sizeof(int)*np);saveBest();
        fprintf(stderr,"best=%d\n",bestCount);}
}

/* ---------- region DFS ---------- */
static int rx0,ry0,rx1,ry1;
static unsigned char occ[NC];
static int rBest; static int rSol[200]; static int rN;
static int bestRSol[200];
static long long rNodes, rLimit;

static void dfsRegion(void){
    if(rNodes>rLimit) return;
    int cell=-1;
    for(int y=ry0;y<ry1;y++){for(int x=rx0;x<rx1;x++){int c=y*W+x; if(!occ[c]){cell=c;break;}} if(cell>=0)break;}
    if(cell<0){ if(rN>rBest){rBest=rN;memcpy(bestRSol,rSol,sizeof(int)*rN);} return; }
    rNodes++;
    int rem=0;
    for(int y=ry0;y<ry1;y++)for(int x=rx0;x<rx1;x++) if(!occ[y*W+x]) rem++;
    if(rN + rem/7 <= rBest) return;
    int n=cntBC[cell]; int *lst=byCell[cell];
    for(int ii=0;ii<n;ii++){
        int p=lst[ii];
        int ok=1;
        for(int k=0;k<7;k++){int c=pl[p][k]; int x=c%W,y=c/W;
            if(x<rx0||x>=rx1||y<ry0||y>=ry1){ok=0;break;} if(occ[c]){ok=0;break;}}
        if(!ok)continue;
        for(int k=0;k<7;k++)occ[pl[p][k]]=1;
        rSol[rN++]=p;
        dfsRegion();
        rN--;
        for(int k=0;k<7;k++)occ[pl[p][k]]=0;
        if(rNodes>rLimit) return;
    }
    occ[cell]=1;
    dfsRegion();
    occ[cell]=0;
}

static int intersects(int p,int x0,int y0,int x1,int y1){
    for(int k=0;k<7;k++){int c=pl[p][k];int x=c%W,y=c/W; if(x>=x0&&x<x1&&y>=y0&&y<y1) return 1;}
    return 0;
}

static int regionImprove(int x0,int y0,int x1,int y1,long long limit){
    int remv[200],nrem=0;
    for(int i=0;i<np;i++) if(intersects(pieces[i],x0,y0,x1,y1)) remv[nrem++]=pieces[i];
    rx0=x0;ry0=y0;rx1=x1;ry1=y1;
    memset(occ,0,sizeof(occ));
    for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++) occ[y*W+x]=0;
    rBest=0;rN=0;rNodes=0;rLimit=limit;
    dfsRegion();
    if(rBest>=nrem){
        /* commit */
        int nnp=0;
        for(int i=0;i<np;i++) if(!intersects(pieces[i],x0,y0,x1,y1)) pieces[nnp++]=pieces[i];
        for(int i=0;i<rBest;i++) pieces[nnp++]=bestRSol[i];
        np=nnp;
        /* rebuild grid */
        memset(grid,0,sizeof(grid));
        for(int i=0;i<np;i++)for(int k=0;k<7;k++) grid[pl[pieces[i]][k]]=1;
        return rBest-nrem;
    }
    return 0;
}

static void greedyInit(void){
    memset(grid,0,sizeof(grid)); np=0;
    int order[NC]; for(int i=0;i<NC;i++)order[i]=i;
    for(int i=NC-1;i>0;i--){int j=rand()%(i+1);int t=order[i];order[i]=order[j];order[j]=t;}
    for(int oi=0;oi<NC;oi++){
        int c=order[oi]; if(grid[c])continue;
        int n=cntBC[c]; int *lst=byCell[c];
        int cand[64],nc=0;
        for(int ii=0;ii<n;ii++){int p=lst[ii];int ok=1;
            for(int k=0;k<7;k++) if(grid[pl[p][k]]){ok=0;break;}
            if(ok)cand[nc++]=p;}
        if(nc){int p=cand[rand()%nc];
            for(int k=0;k<7;k++)grid[pl[p][k]]=1;
            pieces[np++]=p;}
    }
    recordIfBest();
}

static void loadInit(const char*fn){
    memset(grid,0,sizeof(grid)); np=0;
    FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"no init\n");return;}
    int v[14];
    while(1){
        int got=0;
        for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1) break; got++; }
        if(got<14) break;
        /* find matching placement */
        int base=v[1]*W+v[0];
        int found=-1;
        for(int ii=0;ii<cntBC[base];ii++){
            int p=byCell[base][ii];
            int m[7]; for(int k=0;k<7;k++) m[k]=0;
            for(int k=0;k<7;k++){
                int c=v[2*k+1]*W+v[2*k];
                for(int j=0;j<7;j++) if(pl[p][j]==c){m[j]=1;break;}
            }
            int all=1; for(int k=0;k<7;k++) if(!m[k]){all=0;break;}
            if(all){found=p;break;}
        }
        if(found<0){fprintf(stderr,"init: no match\n");continue;}
        for(int k=0;k<7;k++) grid[pl[found][k]]=1;
        pieces[np++]=found;
    }
    fclose(f);
    recordIfBest();
}

int main(int argc,char**argv){
    buildShapes(); genPl();
    int seed=argc>1?atoi(argv[1]):1;
    double tl=argc>2?atof(argv[2]):10.0;
    int rmin=argc>3?atoi(argv[3]):6;
    int rmax=argc>4?atoi(argv[4]):10;
    srand(seed);
    clock_t t0=clock();
    if(argc>5) loadInit(argv[5]); else greedyInit();
    long long iters=0;
    while(1){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tl) break;
        iters++;
        int s=rmin+rand()%(rmax-rmin+1);
        int x0,y0;
        if(rand()%100<55){
            /* center on random empty cell */
            int tries=0,c=-1;
            while(tries<200){int cc=rand()%NC; if(!grid[cc]){c=cc;break;} tries++;}
            if(c<0){x0=rand()%(W-s+1);y0=rand()%(H-s+1);}
            else{int cx=c%W,cy=c/W; x0=cx-s/2; y0=cy-s/2;
                 if(x0<0)x0=0; if(y0<0)y0=0; if(x0+s>W)x0=W-s; if(y0+s>H)y0=H-s;}
        } else {x0=rand()%(W-s+1);y0=rand()%(H-s+1);}
        regionImprove(x0,y0,x0+s,y0+s, 30000);
        recordIfBest();
    }
    printf("seed=%d best=%d iters=%lld\n",seed,bestCount,iters);
    return 0;
}

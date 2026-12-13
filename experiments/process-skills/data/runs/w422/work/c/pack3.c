#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000
#define PC 7

static int shapes[8][PC][2];
static int nsh, npl;
static int pl[MAXP][PC];
static int pb[4][MAXP]; /* minx,maxx,miny,maxy */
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
            pb[0][id]=ox; pb[1][id]=ox+w; pb[2][id]=oy; pb[3][id]=oy+h;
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
        int cand[256],nc=0;
        for(int t=cstart[bestc];t<cstart[bestc+1];t++){int q=clist[t]; if(blocked[q]==0) cand[nc++]=q;}
        if(nc==0) { cnt[bestc]=0; continue; }
        int pick = randomize? cand[rndi(nc)] : cand[0];
        doPlace(pick); sol[np++]=pick;
    }
    return np;
}

/* ---------- local region solve ---------- */
#define MAXSLOT 1200
static int slotcell[MAXSLOT]; static int nslot;
static int cellslot[NC];
static int sfree[MAXSLOT];
static int scol[MAXSLOT][24]; static int sncol[MAXSLOT];
static int dfsBest, dfsSolN, dfsCurN;
static int dfsSol[300], dfsCur[300];
static long nodes, nodeLimit;

static void dfs(int placed){
    if(placed>dfsBest){ dfsBest=placed; dfsSolN=dfsCurN; memcpy(dfsSol,dfsCur,sizeof(int)*dfsCurN); }
    if(nodes++>nodeLimit) return;
    int freecnt=0, first=-1, bestv=1000;
    for(int i=0;i<nslot;i++) if(sfree[i]){ freecnt++;
        int v=sncol[i];
        if(v<bestv){bestv=v;first=i;}
        else if(v==bestv && (rnd()&1)){first=i;}
    }
    if(first<0) return;
    if(placed + freecnt/PC <= dfsBest) return;
    int s=first;
    for(int a=0;a<sncol[s];a++){
        int q=scol[s][a]; int ok=1;
        for(int m=0;m<PC;m++){ if(!sfree[cellslot[pl[q][m]]]){ok=0;break;} }
        if(!ok) continue;
        for(int m=0;m<PC;m++) sfree[cellslot[pl[q][m]]]=0;
        dfsCur[dfsCurN++]=q;
        dfs(placed+1);
        dfsCurN--;
        for(int m=0;m<PC;m++) sfree[cellslot[pl[q][m]]]=1;
        if(nodes>nodeLimit) return;
    }
    sfree[s]=0;
    dfs(placed);
    sfree[s]=1;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    long seed = argc>2? atol(argv[2]) : 12345;
    rngs ^= (unsigned long long)seed*2654435761ULL;
    enumshapes(); enumplacements();
    int *sol=malloc(sizeof(int)*MAXP);
    int *cur=malloc(sizeof(int)*MAXP);
    int *tmpSol=malloc(sizeof(int)*MAXP);
    clock_t t0=clock();
    int np=greedy(sol,1);
    int best=np; memcpy(cur,sol,sizeof(int)*np); int curN=np;
    int bestN=best; memcpy(sol,cur,sizeof(int)*curN);
    fprintf(stderr,"greedy %d\n",best);
    int iters=0;
    int WLO=5,WHI=10;
    int sinceImp=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        iters++;
        if(sinceImp>3000){ memcpy(cur,sol,sizeof(int)*bestN); curN=bestN; sinceImp=0; }
        memset(occ,0xff,sizeof(occ));
        for(int i=0;i<curN;i++){ int id=cur[i]; for(int k=0;k<PC;k++) occ[pl[id][k]]=id; }
        int ww=WLO+rndi(WHI-WLO+1), wh=WLO+rndi(WHI-WLO+1);
        int x0=rndi(N-ww+1), y0=rndi(N-wh+1);
        int x1=x0+ww, y1=y0+wh;
        /* removed pieces */
        int removed[600], nr=0;
        for(int y=y0;y<y1;y++)for(int x=x0;x<x1;x++){ int id=occ[y*N+x]; if(id>=0){
            int dup=0; for(int j=0;j<nr;j++) if(removed[j]==id){dup=1;break;}
            if(!dup) removed[nr++]=id; } }
        int newN=0;
        for(int i=0;i<curN;i++){ int id=cur[i]; int isrem=0; for(int j=0;j<nr;j++) if(removed[j]==id){isrem=1;break;} if(!isrem) tmpSol[newN++]=id; }
        memset(occ,0xff,sizeof(occ));
        for(int i=0;i<newN;i++){int id=tmpSol[i]; for(int k=0;k<PC;k++) occ[pl[id][k]]=id;}
        /* region R = window+3 */
        int rx0=x0-3, ry0=y0-3, rx1=x1+3, ry1=y1+3;
        if(rx0<0)rx0=0; if(ry0<0)ry0=0; if(rx1>N)rx1=N; if(ry1>N)ry1=N;
        nslot=0;
        for(int y=ry0;y<ry1;y++)for(int x=rx0;x<rx1;x++){ int c=y*N+x; cellslot[c]=nslot; slotcell[nslot]=c; sfree[nslot]=(occ[c]<0); nslot++; }
        /* build candidate lists */
        for(int i=0;i<nslot;i++) sncol[i]=0;
        for(int i=0;i<nslot;i++){
            int c=slotcell[i];
            if(!sfree[i]) continue;
            int cntl=0;
            for(int t=cstart[c];t<cstart[c+1];t++){ int q=clist[t];
                if(pb[0][q]<rx0||pb[1][q]>=rx1||pb[2][q]<ry0||pb[3][q]>=ry1) continue;
                if(cntl<24) scol[i][cntl++]=q;
            }
            sncol[i]=cntl;
        }
        dfsBest=0; dfsSolN=0; dfsCurN=0; nodes=0; nodeLimit=4000;
        dfs(0);
        if(dfsBest>nr || (dfsBest==nr && (rnd()&3)==0)){
            for(int i=0;i<dfsSolN;i++) tmpSol[newN++]=dfsSol[i];
            memcpy(cur,tmpSol,sizeof(int)*newN); curN=newN;
            if(curN>bestN){ bestN=curN; memcpy(sol,cur,sizeof(int)*curN); sinceImp=0;
                fprintf(stderr,"it %d best %d\n",iters,bestN);
                FILE*f=fopen("/work/best.txt","w");
                for(int i=0;i<bestN;i++){ for(int k=0;k<PC;k++) fprintf(f,"%s%d %d",k?" ":"",pl[sol[i]][k]%N,pl[sol[i]][k]/N); fprintf(f,"\n"); }
                fclose(f);
            } else sinceImp++;
        } else sinceImp++;
    }
    fprintf(stderr,"done iters=%d best=%d\n",iters,bestN);
    return 0;
}

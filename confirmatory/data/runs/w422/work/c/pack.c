#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXP 20000
#define PC 7

static int shapes[8][PC][2];
static int nsh;

static int npl;
static int pl[MAXP][PC];
static int occ[NC];
static int blocked[MAXP];
static int cnt[NC];
static int cstart[NC+1], clist[MAXP*PC];
static int bestcntGlobal = 0;
static int bestSol[MAXP]; static int bestSolN=0;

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
            npl++;
        }
    }
    // CSR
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

// greedy; returns number of pieces, fills sol[]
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
        // collect valid placements covering bestc
        int cand[64],nc=0;
        for(int t=cstart[bestc];t<cstart[bestc+1];t++){int q=clist[t]; if(blocked[q]==0) cand[nc++]=q;}
        if(nc==0) { cnt[bestc]=0; continue; } // shouldn't happen
        int pick = randomize? cand[rndi(nc)] : cand[0];
        doPlace(pick); sol[np++]=pick;
    }
    return np;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 10.0;
    enumshapes(); enumplacements();
    fprintf(stderr,"npl=%d nsh=%d\n",npl,nsh);
    int *sol=malloc(sizeof(int)*MAXP);
    clock_t t0=clock();
    int iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        int np=greedy(sol,1);
        iters++;
        if(np>bestcntGlobal){ bestcntGlobal=np; memcpy(bestSol,sol,sizeof(int)*np); bestSolN=np;
            fprintf(stderr,"iter %d best %d\n",iters,np);
            FILE*f=fopen("/work/best.txt","w");
            for(int i=0;i<np;i++){ for(int k=0;k<PC;k++) fprintf(f,"%s%d %d",k?" ":"",pl[bestSol[i]][k]%N,pl[bestSol[i]][k]/N); fprintf(f,"\n"); }
            fclose(f);
        }
    }
    fprintf(stderr,"done iters=%d best=%d\n",iters,bestcntGlobal);
    return 0;
}

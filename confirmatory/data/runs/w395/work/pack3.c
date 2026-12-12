#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
static const int SH[8][7][2]={
{{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
{{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
{{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
{{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
{{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
{{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
{{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};
static int rows[40000*7];
static int P;
static int cellStart[NC+1], cellList[40000*7];
static int alive[40000], colsize[NC], occ[NC], cellPiece[NC];
static int stk[400000], stkn;
static int chosen[40000], base_stk[40000], nchosen;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static inline void place(int p){
    int *c=&rows[p*7];
    for(int i=0;i<7;i++){ occ[c[i]]=1; cellPiece[c[i]]=p; }
    base_stk[nchosen]=stkn;
    for(int i=0;i<7;i++){
        int cell=c[i];
        for(int k=cellStart[cell];k<cellStart[cell+1];k++){
            int q=cellList[k];
            if(alive[q]){
                alive[q]=0; stk[stkn++]=q;
                int *d=&rows[q*7];
                for(int j=0;j<7;j++) colsize[d[j]]--;
            }
        }
    }
    chosen[nchosen++]=p;
}
static inline void undo(void){
    nchosen--;
    int p=chosen[nchosen];
    int *c=&rows[p*7];
    for(int i=0;i<7;i++){ occ[c[i]]=0; cellPiece[c[i]]=-1; }
    int base=base_stk[nchosen];
    for(int k=stkn-1;k>=base;k--){
        int q=stk[k]; alive[q]=1;
        int *d=&rows[q*7];
        for(int j=0;j<7;j++) colsize[d[j]]++;
    }
    stkn=base;
}
static void rebuild(int *kept,int nk){
    for(int c=0;c<NC;c++){ occ[c]=0; cellPiece[c]=-1; colsize[c]=0; }
    for(int i=0;i<nk;i++){
        int p=kept[i];
        for(int j=0;j<7;j++){ int c=rows[p*7+j]; occ[c]=1; cellPiece[c]=p; }
    }
    for(int q=0;q<P;q++){
        int *d=&rows[q*7]; int bad=0;
        for(int j=0;j<7;j++) if(occ[d[j]]){ bad=1; break; }
        alive[q]=bad?0:1;
    }
    for(int q=0;q<P;q++) if(alive[q]){
        int *d=&rows[q*7];
        for(int j=0;j<7;j++) colsize[d[j]]++;
    }
    stkn=0; nchosen=0;
}

/* greedy fill with 1-step lookahead; returns number of new pieces in chosen[] */
static int fill(void){
    for(;;){
        int bestc=-1,bestn=1<<30;
        for(int c=0;c<NC;c++){ int s=colsize[c]; if(s>0&&s<bestn){bestn=s;bestc=c; if(s==1)break;} }
        if(bestc<0) break;
        int start=cellStart[bestc], end=cellStart[bestc+1];
        int cand[64], nc=0;
        for(int k=start;k<end;k++){ int q=cellList[k]; if(alive[q]) cand[nc++]=q; }
        if(nc==0) break;
        int bestq=cand[0], bestdead=1<<30;
        int lim=nc<10?nc:10;
        int idx[64];
        for(int i=0;i<nc;i++) idx[i]=i;
        if(nc>lim) for(int i=0;i<lim;i++){ int j=i+rnd(nc-i); int t=idx[i];idx[i]=idx[j];idx[j]=t; }
        for(int t=0;t<lim;t++){
            int q=cand[idx[t]];
            place(q);
            int d=0;
            for(int c=0;c<NC;c++) if(!occ[c]&&colsize[c]==0) d++;
            undo();
            if(d<bestdead||(d==bestdead&&(xr()&1))){ bestdead=d; bestq=q; }
        }
        place(bestq);
    }
    return nchosen;
}

static int sol[40000], best[40000], newsol[40000], kept[40000];
static int nsol=0, nbest=0;

static void save(void){
    FILE*f=fopen("/work/best3.txt","w");
    for(int i=0;i<nbest;i++){
        int p=best[i];
        for(int j=0;j<7;j++){ int cell=rows[p*7+j]; fprintf(f,"%d %d ",cell%N,cell/N); }
        fprintf(f,"\n");
    }
    fclose(f);
}

int main(int argc,char**argv){
    double tlimit=argc>1?atof(argv[1]):10.0;
    rs=argc>2?strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL:88172645463325252ULL;
    P=0;
    for(int s=0;s<8;s++){
        int mx=0,my=0;
        for(int i=0;i<7;i++){ if(SH[s][i][0]>mx)mx=SH[s][i][0]; if(SH[s][i][1]>my)my=SH[s][i][1]; }
        for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
            for(int i=0;i<7;i++) rows[P*7+i]=(oy+SH[s][i][1])*N+(ox+SH[s][i][0]);
            P++;
        }
    }
    static int cnt[NC];
    for(int p=0;p<P;p++) for(int i=0;i<7;i++) cnt[rows[p*7+i]]++;
    int acc=0;
    for(int c=0;c<NC;c++){ cellStart[c]=acc; acc+=cnt[c]; }
    cellStart[NC]=acc;
    static int fp2[NC];
    for(int p=0;p<P;p++) for(int i=0;i<7;i++){ int c=rows[p*7+i]; cellList[cellStart[c]+fp2[c]++]=p; }

    clock_t t0=clock();
    /* initial */
    rebuild(NULL,0);
    int n=fill();
    memcpy(sol,chosen,n*sizeof(int)); nsol=n;
    nbest=nsol; memcpy(best,sol,nsol*sizeof(int)); save();
    fprintf(stderr,"init %d\n",nsol);

    long iters=0, acc2=0;
    static int deadc[NC];
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        iters++;
        int nd=0;
        for(int c=0;c<NC;c++) if(!occ[c]&&colsize[c]==0) deadc[nd++]=c;
        if(nd==0){ nbest=nsol; memcpy(best,sol,nsol*sizeof(int)); save(); break; }
        int c=deadc[rnd(nd)];
        int q=cellList[cellStart[c]+rnd(cellStart[c+1]-cellStart[c])];
        /* pieces conflicting with q */
        int conf[8], ncf=0;
        for(int j=0;j<7;j++){
            int cp=cellPiece[rows[q*7+j]];
            if(cp>=0){
                int seen=0;
                for(int t=0;t<ncf;t++) if(conf[t]==cp){seen=1;break;}
                if(!seen) conf[ncf++]=cp;
            }
        }
        int nk=0;
        for(int i=0;i<nsol;i++){
            int skip=0;
            for(int t=0;t<ncf;t++) if(conf[t]==sol[i]){skip=1;break;}
            if(!skip) kept[nk++]=sol[i];
        }
        rebuild(kept,nk);
        place(q);
        int m=fill();
        int nn=nk+m;
        int pos=0;
        for(int i=0;i<nk;i++) newsol[pos++]=kept[i];
        for(int i=0;i<m;i++) newsol[pos++]=chosen[i];
        if(nn>=nsol || (nn==nsol-1 && rnd(100)<15)){
            nsol=nn; memcpy(sol,newsol,nsol*sizeof(int)); acc2++;
            if(nsol>nbest){ nbest=nsol; memcpy(best,sol,nsol*sizeof(int)); save(); fprintf(stderr,"best %d it %ld\n",nbest,iters); }
        } else {
            rebuild(sol,nsol);
        }
    }
    fprintf(stderr,"done iters=%ld accepted=%ld best=%d\n",iters,acc2,nbest);
    return 0;
}

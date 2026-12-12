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
static int alive[40000], colsize[NC], occ[NC];
static int deadcnt;
static int stk[400000]; static int stkn;
static int chosen[40000], base_stk[40000]; static int nchosen;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static inline void place(int p){
    int *c=&rows[p*7];
    for(int i=0;i<7;i++) occ[c[i]]=1;
    base_stk[nchosen]=stkn;
    for(int i=0;i<7;i++){
        int cell=c[i];
        for(int k=cellStart[cell];k<cellStart[cell+1];k++){
            int q=cellList[k];
            if(alive[q]){
                alive[q]=0; stk[stkn++]=q;
                int *d=&rows[q*7];
                for(int j=0;j<7;j++){
                    int cc=d[j];
                    if(--colsize[cc]==0 && !occ[cc]) deadcnt++;
                }
            }
        }
    }
    chosen[nchosen++]=p;
}
static inline void undo(void){
    nchosen--;
    int p=chosen[nchosen];
    int *c=&rows[p*7];
    for(int i=0;i<7;i++) occ[c[i]]=0;
    int base=base_stk[nchosen];
    for(int k=stkn-1;k>=base;k--){
        int q=stk[k]; alive[q]=1;
        int *d=&rows[q*7];
        for(int j=0;j<7;j++){ int cc=d[j]; if(colsize[cc]++==0 && !occ[cc]) deadcnt--; }
    }
    stkn=base;
}
static void reset(void){
    for(int p=0;p<P;p++) alive[p]=1;
    for(int c=0;c<NC;c++){ colsize[c]=cellStart[c+1]-cellStart[c]; occ[c]=0; }
    deadcnt=0; stkn=0; nchosen=0;
}

static int fill(int *out){
    for(;;){
        int bestc=-1,bestn=1<<30;
        for(int c=0;c<NC;c++){ int s=colsize[c]; if(s>0 && s<bestn){bestn=s;bestc=c; if(s==1)break;} }
        if(bestc<0) break;
        int start=cellStart[bestc], end=cellStart[bestc+1];
        int cand[128], nc=0;
        for(int k=start;k<end;k++){ int q=cellList[k]; if(alive[q]) cand[nc++]=q; }
        if(nc==0){ /* dead cell: mark by removing? cannot; break */ break; }
        int bestq=cand[0], bestdead=1<<30;
        int lim = nc<=8?nc:8;
        /* random subset if many */
        int idx[128];
        for(int i=0;i<nc;i++) idx[i]=i;
        if(nc>lim){ for(int i=0;i<lim;i++){ int j=i+(int)(xr()%(nc-i)); int t=idx[i];idx[i]=idx[j];idx[j]=t; } }
        for(int t=0;t<lim;t++){
            int q=cand[idx[t]];
            place(q);
            int sc=deadcnt;
            undo();
            if(sc<bestdead || (sc==bestdead && (xr()&1))){ bestdead=sc; bestq=q; }
        }
        place(bestq);
    }
    memcpy(out,chosen,nchosen*sizeof(int));
    return nchosen;
}

int main(int argc,char**argv){
    double tlimit=argc>1?atof(argv[1]):30.0;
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
    static int fillp[NC];
    for(int p=0;p<P;p++) for(int i=0;i<7;i++){ int c=rows[p*7+i]; cellList[cellStart[c]+fillp[c]++]=p; }
    fprintf(stderr,"P=%d\n",P);

    static int sol[40000], cur[40000], best[40000];
    int bestn=0, curn=0;
    clock_t t0=clock();
    long iters=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        iters++;
        int n;
        if(curn==0 || (xr()%100)<40){
            reset();
            n=fill(sol);
            memcpy(cur,sol,n*sizeof(int)); curn=n;
        } else {
            int r=1+(int)(xr()%10);
            static int rem[40000]; 
            for(int i=0;i<curn;i++) rem[i]=i;
            for(int i=0;i<r&&i<curn;i++){ int j=i+(int)(xr()%(curn-i)); int t=rem[i];rem[i]=rem[j];rem[j]=t; }
            static char skip[40000]; memset(skip,0,curn);
            for(int i=0;i<r&&i<curn;i++) skip[rem[i]]=1;
            static int keep[40000]; int nk=0;
            for(int i=0;i<curn;i++) if(!skip[i]) keep[nk++]=cur[i];
            reset();
            for(int i=0;i<nk;i++) place(keep[i]);
            n=fill(sol);
            memcpy(cur,sol,n*sizeof(int)); curn=n;
        }
        if(curn>bestn){
            bestn=curn; memcpy(best,cur,bestn*sizeof(int));
            printf("best %d iter %ld\n",bestn,iters); fflush(stdout);
            FILE*f=fopen("/work/best.txt","w");
            for(int i=0;i<bestn;i++){
                int p=best[i];
                for(int j=0;j<7;j++){ int cell=rows[p*7+j]; fprintf(f,"%d %d ",cell%N,cell/N); }
                fprintf(f,"\n");
            }
            fclose(f);
        }
    }
    fprintf(stderr,"iters=%ld best=%d\n",iters,bestn);
    return 0;
}

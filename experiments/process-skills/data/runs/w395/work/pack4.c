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
static int rows[20000*7];
static int P;
static int cellStart[NC+1], cellList[20000*7];
static short cntBlock[20000];
static int alive_[20000], colsize[NC], occ[NC], cellPiece[NC];
static int deadcnt;
static int filllist[20000];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }

static inline void place(int p){
    int *c=&rows[p*7];
    for(int i=0;i<7;i++){ occ[c[i]]=1; cellPiece[c[i]]=p; }
    for(int i=0;i<7;i++){
        int cell=c[i];
        for(int k=cellStart[cell];k<cellStart[cell+1];k++){
            int q=cellList[k];
            if(cntBlock[q]++==0){
                alive_[q]=0;
                int *d=&rows[q*7];
                for(int j=0;j<7;j++){ int cc=d[j]; if(--colsize[cc]==0 && !occ[cc]) deadcnt++; }
            }
        }
    }
}
static inline void unplace(int p){
    int *c=&rows[p*7];
    for(int i=0;i<7;i++){
        int cell=c[i];
        for(int k=cellStart[cell];k<cellStart[cell+1];k++){
            int q=cellList[k];
            if(--cntBlock[q]==0){
                alive_[q]=1;
                int *d=&rows[q*7];
                for(int j=0;j<7;j++){ int cc=d[j]; if(colsize[cc]++==0 && !occ[cc]) deadcnt--; }
            }
        }
    }
    for(int i=0;i<7;i++){ occ[c[i]]=0; cellPiece[c[i]]=-1; }
}

static int fill(void){
    int nf=0;
    for(;;){
        int bestc=-1,bestn=1<<30;
        for(int c=0;c<NC;c++){ int s=colsize[c]; if(s>0&&s<bestn){bestn=s;bestc=c; if(s==1)break;} }
        if(bestc<0) break;
        int start=cellStart[bestc],end=cellStart[bestc+1];
        int cand[64],nc=0;
        for(int k=start;k<end;k++){ int q=cellList[k]; if(alive_[q]) cand[nc++]=q; }
        if(nc==0) break;
        int lim=nc<10?nc:10, idx[64];
        for(int i=0;i<nc;i++) idx[i]=i;
        if(nc>lim) for(int i=0;i<lim;i++){ int j=i+rnd(nc-i); int t=idx[i];idx[i]=idx[j];idx[j]=t; }
        int bestq=cand[idx[0]],bd=1<<30;
        for(int t=0;t<lim;t++){
            int q=cand[idx[t]];
            place(q); int d=deadcnt; unplace(q);
            if(d<bd||(d==bd&&(xr()&1))){ bd=d; bestq=q; }
        }
        if((xr()&3)==0) bestq=cand[idx[rnd(lim)]];
        place(bestq); filllist[nf++]=bestq;
    }
    return nf;
}

static int sol[20000], keep[20000], newsol[20000];
static int nsol=0, nbest=0, THRESH=274;

static void save(int *s,int n){
    FILE*f=fopen("/work/best4.txt","w");
    for(int i=0;i<n;i++){
        int p=s[i];
        for(int j=0;j<7;j++){ int cell=rows[p*7+j]; fprintf(f,"%d %d ",cell%N,cell/N); }
        fprintf(f,"\n");
    }
    fclose(f);
    if(n>THRESH){
        f=fopen("/work/solution.txt","w");
        for(int i=0;i<n;i++){
            int p=s[i];
            for(int j=0;j<7;j++){ int cell=rows[p*7+j]; fprintf(f,"%d %d ",cell%N,cell/N); }
            fprintf(f,"\n");
        }
        fclose(f);
    }
}

int main(int argc,char**argv){
    double tlimit=argc>1?atof(argv[1]):3.0;
    if(argc>2) rs=strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
    if(argc>3) THRESH=atoi(argv[3]);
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
    for(int p=0;p<P;p++){ cntBlock[p]=0; alive_[p]=1; }
    for(int c=0;c<NC;c++){ colsize[c]=cnt[c]; occ[c]=0; cellPiece[c]=-1; }
    deadcnt=0;

    clock_t t0=clock();
    int nf=fill();
    nsol=nf; memcpy(sol,filllist,nf*sizeof(int));
    nbest=nsol; save(sol,nsol);
    fprintf(stderr,"init %d\n",nsol);

    static int deadc[NC];
    long iters=0, acc2=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
        iters++;
        if(deadcnt==0){ nbest=nsol; memcpy(sol,sol,nsol*sizeof(int)); save(sol,nsol); break; }
        int nd=0;
        for(int c=0;c<NC;c++) if(!occ[c]&&colsize[c]==0) deadc[nd++]=c;
        if(nd==0) break;
        int c=deadc[rnd(nd)];
        int r=1+rnd(3);
        int x=c%N,y=c/N;
        int rem[128],nrem=0;
        for(int dy=-r;dy<=r;dy++){ int yy=y+dy; if(yy<0||yy>=N) continue;
            for(int dx=-r;dx<=r;dx++){ int xx=x+dx; if(xx<0||xx>=N) continue;
                int pp=cellPiece[yy*N+xx];
                if(pp>=0){ int seen=0; for(int t=0;t<nrem;t++) if(rem[t]==pp){seen=1;break;}
                    if(!seen) rem[nrem++]=pp; } } }
        for(int i=0;i<nrem;i++) unplace(rem[i]);
        int nk=0;
        for(int i=0;i<nsol;i++){
            int skip=0;
            for(int t=0;t<nrem;t++) if(sol[i]==rem[t]){skip=1;break;}
            if(!skip) keep[nk++]=sol[i];
        }
        int m=fill();
        int nn=nk+m;
        if(nn>=nsol || (nn==nsol-1 && rnd(100)<20)){
            for(int i=0;i<nk;i++) newsol[i]=keep[i];
            for(int i=0;i<m;i++) newsol[nk+i]=filllist[i];
            nsol=nn; memcpy(sol,newsol,nsol*sizeof(int)); acc2++;
            if(nsol>nbest){ nbest=nsol; save(sol,nsol); fprintf(stderr,"best %d it %ld\n",nbest,iters); }
        } else {
            for(int i=0;i<m;i++) unplace(filllist[i]);
            for(int i=0;i<nrem;i++) place(rem[i]);
        }
    }
    fprintf(stderr,"done it=%ld acc=%ld best=%d\n",iters,acc2,nbest);
    return 0;
}

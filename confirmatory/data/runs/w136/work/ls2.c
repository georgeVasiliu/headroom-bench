#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef NN
#define NN 20
#endif
#define N NN

static int L[N][N];
static int pos[N][N];
static int cnt[N][N];
static long T;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>11); }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static double rnd01(void){ return (rnd()%1000000)/1000000.0; }

static int cc(int r1,int r2){
    int s=0,c,d;
    for(c=0;c<N;c++){ d=pos[r1][L[r2][c]]; if(d!=c && L[r2][d]==L[r1][c]) s++; }
    return s>>1;
}
static void build(void){
    int r,c,s;
    for(r=0;r<N;r++) for(s=0;s<N;s++) pos[r][s]=-1;
    for(r=0;r<N;r++) for(c=0;c<N;c++) pos[r][L[r][c]]=c;
    T=0;
    for(r=0;r<N;r++) for(c=0;c<N;c++) cnt[r][c]=0;
    for(r=0;r<N;r++) for(c=r+1;c<N;c++){ int v=cc(r,c); cnt[r][c]=cnt[c][r]=v; T+=v; }
}
static void transpose(void){
    int r,c;
    for(r=0;r<N;r++) for(c=r+1;c<N;c++){ int t=L[r][c]; L[r][c]=L[c][r]; L[c][r]=t; }
    build();
}
static void write_sol(const char*fn){
    FILE*f=fopen(fn,"w"); int r,c;
    for(r=0;r<N;r++){ for(c=0;c<N;c++){ if(c) fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f);} 
    fclose(f);
}
static int read_sol(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return 0;
    for(int r=0;r<N;r++) for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){ fclose(f); return 0; }
    fclose(f); return 1;
}
static long bestT=-1;
static char bestfile[512];
static void note_best(void){ if(T>bestT){ bestT=T; write_sol(bestfile);} }

/* batched row trade: swap values of rows r1,r2 on a chosen union of cycles */
static int mask[N];
static int do_move(int r1,int r2,int pct){
    int c,d, any=0, all=1;
    /* cycle membership: mark cycles */
    int visited[N]; for(c=0;c<N;c++) visited[c]=0;
    for(c=0;c<N;c++){
        if(visited[c]) continue;
        int cyc[N], k=0, x=c;
        do{ visited[x]=1; cyc[k++]=x; x=pos[r1][L[r2][x]]; }while(x!=c && k<N);
        int take = (rnd()%100 < (unsigned)pct);
        if(k==N) take=0;
        for(int i=0;i<k;i++) mask[cyc[i]]=take;
        if(take) any=1; else all=0;
    }
    if(!any) return -1;   /* nothing selected */
    if(all) return -1;    /* full row swap: no-op */
    (void)d;
    for(c=0;c<N;c++) if(mask[c]){ int a=L[r1][c], b=L[r2][c]; L[r1][c]=b; L[r2][c]=a; pos[r1][b]=c; pos[r2][a]=c; }
    return 0;
}

int main(int argc,char**argv){
    double timelim = argc>1? atof(argv[1]) : 5.0;
    int seed = argc>2? atoi(argv[2]) : 1;
    const char*outfn = argc>3? argv[3] : "best.txt";
    int initmode = argc>4? atoi(argv[4]) : 0;
    const char*infn = argc>5? argv[5] : "";
    int pct = argc>6? atoi(argv[6]) : 50;
    snprintf(bestfile,sizeof bestfile,"%s",outfn);
    rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
    for(int i=0;i<100;i++) rnd();
    int r,c;
    if(initmode==1){
        for(r=0;r<N;r++) for(c=0;c<N;c++){
            int ra=r%4, rb=r/4, ca=c%4, cb=c/4;
            L[r][c]=(ra^ca) + 4*((rb+cb)%(N/4));
        }
    } else if(initmode==3){ /* dihedral group table order N (N even) */
        int m=N/2;
        for(r=0;r<N;r++) for(c=0;c<N;c++){
            int i1=r%m,b1=r/m,i2=c%m,b2=c/m;
            int i,b;
            if(b1==0){ i=(i1+i2)%m; b=b2; } else { i=((i1-i2)%m+m)%m; b=1-b2; }
            L[r][c]=i+b*m;
        }
    } else if(initmode==4){
        if(!read_sol(infn)){ fprintf(stderr,"cannot read %s\n",infn); return 1; }
    } else if(initmode==2){
        for(r=0;r<N;r++) for(c=0;c<N;c++) L[r][c]=(r+c)%N;
        build();
        for(long it=0; it<30000; it++){
            int r1=rndi(N), r2=rndi(N); if(r1==r2) continue;
            if(do_move(r1,r2,50)==0) build();
        }
    } else {
        for(r=0;r<N;r++) for(c=0;c<N;c++) L[r][c]=(r+c)%N;
    }
    build();
    bestT=T; write_sol(bestfile);
    clock_t start=clock();
    double limit=timelim*CLOCKS_PER_SEC;
    double thr=4.0;
    long acc=0, steps=0;
    int epoch=0;
    while(clock()-start < limit){
        long eacc=0, estep=0;
        for(long it=0; it<2000; it++){
            int r1=rndi(N), r2=rndi(N); if(r1==r2) continue;
            int oldsum=0,newsum=0;
            for(int rr=0;rr<N;rr++){ if(rr==r1||rr==r2) continue; oldsum+=cnt[r1][rr]+cnt[r2][rr]; }
            oldsum+=cnt[r1][r2];
            if(do_move(r1,r2,pct)!=0) continue;
            for(int rr=0;rr<N;rr++){ if(rr==r1||rr==r2) continue; newsum+=cc(r1,rr)+cc(r2,rr); }
            newsum+=cc(r1,r2);
            int d=newsum-oldsum;
            int accept = (d>=-thr);
            if(accept){
                for(int rr=0;rr<N;rr++){ if(rr==r1||rr==r2) continue; int v=cc(r1,rr); cnt[r1][rr]=cnt[rr][r1]=v; v=cc(r2,rr); cnt[r2][rr]=cnt[rr][r2]=v; }
                int v=cc(r1,r2); cnt[r1][r2]=cnt[r2][r1]=v;
                T=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) T+=cnt[a][b];
                acc++; eacc++; note_best();
            } else {
                for(int z=0;z<N;z++) if(mask[z]){ int a=L[r1][z],b=L[r2][z]; L[r1][z]=b; L[r2][z]=a; pos[r1][b]=z; pos[r2][a]=z; }
            }
            estep++; steps++;
            if(clock()-start>=limit) break;
        }
        /* adapt threshold */
        double rate = estep? (double)eacc/estep : 0;
        if(rate>0.30) thr*=0.90; else thr*=1.12;
        if(thr<0.0) thr=0.0; if(thr>30.0) thr=30.0;
        epoch++;
        if(epoch%3==0){ transpose(); note_best(); }
    }
    printf("N=%d best=%ld steps=%ld acc=%ld thr=%.2f\n", N, bestT, steps, acc, thr);
    return 0;
}

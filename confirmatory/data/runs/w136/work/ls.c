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
static long bestT=-1;
static char bestfile[256];
static void note_best(void){ if(T>bestT){ bestT=T; write_sol(bestfile);} }

static int cycbuf[N];
static int getcycle(int r1,int r2,int cstart){
    int k=0,c=cstart,d;
    do{ cycbuf[k++]=c; d=pos[r1][L[r2][c]]; c=d; }while(c!=cstart && k<N);
    return k;
}
static void apply_rowmove(int r1,int r2,int k){
    for(int i=0;i<k;i++){ int c=cycbuf[i]; int a=L[r1][c], b=L[r2][c];
        L[r1][c]=b; L[r2][c]=a; pos[r1][b]=c; pos[r2][a]=c; }
}
static void refresh_pairs(int r1,int r2){
    int r;
    for(r=0;r<N;r++){ if(r==r1||r==r2) continue; int v=cc(r1,r); cnt[r1][r]=cnt[r][r1]=v; v=cc(r2,r); cnt[r2][r]=cnt[r][r2]=v; }
    int v=cc(r1,r2); cnt[r1][r2]=cnt[r2][r1]=v;
    T=0; for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) T+=cnt[a][b];
}

int main(int argc,char**argv){
    double timelim = argc>1? atof(argv[1]) : 5.0;
    int seed = argc>2? atoi(argv[2]) : 1;
    const char*outfn = argc>3? argv[3] : "best.txt";
    int initmode = argc>4? atoi(argv[4]) : 0;
    snprintf(bestfile,sizeof bestfile,"%s",outfn);
    rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
    for(int i=0;i<100;i++) rnd();
    int r,c;
    if(initmode==1){
        for(r=0;r<N;r++) for(c=0;c<N;c++){
            int ra=r%4, rb=r/4, ca=c%4, cb=c/4;
            L[r][c]=(ra^ca) + 4*((rb+cb)%(N/4));
        }
    } else if(initmode==2){
        for(r=0;r<N;r++) for(c=0;c<N;c++) L[r][c]=(r+c)%N;
        build();
        for(long it=0; it<30000; it++){
            int r1=rndi(N), r2=rndi(N); if(r1==r2) continue;
            int k=getcycle(r1,r2,rndi(N));
            if(k==N) continue;
            apply_rowmove(r1,r2,k); refresh_pairs(r1,r2);
            if(rnd()%500==0) transpose();
        }
    } else {
        for(r=0;r<N;r++) for(c=0;c<N;c++) L[r][c]=(r+c)%N;
    }
    build();
    bestT=T; write_sol(bestfile);
    clock_t start=clock();
    double limit=timelim*CLOCKS_PER_SEC;
    double temp=3.0;
    long acc=0, steps=0;
    while(clock()-start < limit){
        for(long it=0; it<1500; it++){
            int r1=rndi(N), r2=rndi(N); if(r1==r2) continue;
            int cs=rndi(N);
            int k=getcycle(r1,r2,cs);
            if(k==N) continue;
            /* trial */
            int oldsum=0,newsum=0;
            for(int rr=0;rr<N;rr++){ if(rr==r1||rr==r2) continue; oldsum+=cnt[r1][rr]+cnt[r2][rr]; }
            oldsum+=cnt[r1][r2];
            apply_rowmove(r1,r2,k);
            for(int rr=0;rr<N;rr++){ if(rr==r1||rr==r2) continue; newsum+=cc(r1,rr)+cc(r2,rr); }
            newsum+=cc(r1,r2);
            int d=newsum-oldsum;
            int accept = (d>=0) || (temp>0.02 && rnd01()<exp((double)d/temp));
            if(accept){
                refresh_pairs(r1,r2); acc++; note_best();
            } else {
                apply_rowmove(r1,r2,k); /* swap back */
            }
            steps++;
            if(clock()-start>=limit) break;
        }
        transpose(); note_best();
        temp*=0.93; if(temp<0.05) temp=3.0;
    }
    printf("N=%d best=%ld steps=%ld acc=%ld\n", N, bestT, steps, acc);
    return 0;
}

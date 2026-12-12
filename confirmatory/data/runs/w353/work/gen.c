#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 20
static int N;
static int L[MAXN][MAXN], inv[MAXN][MAXN];
static int pc[MAXN][MAXN];
static long total;
static inline int pcnt(int r1,int r2){
    int cnt=0;
    for(int s=0;s<N;s++){
        int t=L[r2][inv[r1][s]];
        if(t>s && L[r2][inv[r1][t]]==s) cnt++;
    }
    return cnt;
}
static void recompute(void){
    total=0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)inv[i][L[i][j]]=j;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){pc[i][j]=pcnt(i,j);total+=pc[i][j];}
}
static char outname[256];
static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){ if(j)fprintf(f," "); fprintf(f,"%d",L[i][j]);} fprintf(f,"\n");}
    fclose(f);
}
static unsigned long rngs=88172645463325252ULL;
static inline unsigned long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long)n); }
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static int mulD(int x,int y,int m){
    int a,b,sa,sb;
    if(x<m){a=x;sa=0;}else{a=x-m;sa=1;}
    if(y<m){b=y;sb=0;}else{b=y-m;sb=1;}
    if(!sa&&!sb) return (a+b)%m;
    if(!sa&&sb) return m+((a+b)%m);
    if(sa&&!sb) return m+((a-b+m)%m);
    return (a-b+m)%m;
}
static void makeD(void){ int m=N/2; for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=mulD(i,j,m); }
static void makeCyclic(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N; }
static int loadfile(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return 0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
    fclose(f); return 1;
}
static void randLatin(void){
    makeCyclic(); recompute();
    for(int t=0;t<20*N*N;t++){
        int r1=rnd(N),r2=rnd(N); if(r1==r2)continue;
        int c0=rnd(N),k=0,cur=c0,cyc[MAXN];
        do{ cyc[k++]=cur; cur=inv[r1][L[r2][cur]]; }while(cur!=c0&&k<N);
        for(int i=0;i<k;i++){int c=cyc[i];int t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
        for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
    }
}
static int affected[MAXN*2];
static long savedOld[MAXN*2];
int main(int argc,char**argv){
    N=argc>1?atoi(argv[1]):10;
    int mode=argc>2?atoi(argv[2]):0;
    double T0=argc>3?atof(argv[3]):0.8;
    double T1=argc>4?atof(argv[4]):0.02;
    long iters=argc>5?atol(argv[5]):20000000;
    unsigned long seed=argc>6?(unsigned long)atol(argv[6]):(unsigned long)time(NULL);
    rngs^=seed*2654435761u+12345;
    if(mode==0) makeD();
    else if(mode==1) makeCyclic();
    else if(mode==2) randLatin();
    else { if(!loadfile(argv[7])){printf("load fail\n");return 1;} }
    snprintf(outname,256,"/work/best_n%d_%lu.txt",N,seed);
    recompute();
    long best=total; save(outname);
    printf("N=%d mode=%d start %ld\n",N,mode,total); fflush(stdout);
    for(long it=0; it<iters; it++){
        double T=T0*pow(T1/T0,(double)it/(double)iters);
        int r1=rnd(N),r2=rnd(N); if(r1==r2) continue;
        int c0=rnd(N),k=0,cur=c0,cyc[MAXN];
        do{ cyc[k++]=cur; cur=inv[r1][L[r2][cur]]; }while(cur!=c0&&k<N);
        int na=0;
        for(int x=0;x<N;x++) if(x!=r1){ int lo=r1<x?r1:x, hi=r1<x?x:r1; savedOld[na]=pc[lo][hi]; affected[na++]=lo*MAXN+hi; }
        for(int x=0;x<N;x++) if(x!=r2){ int lo=r2<x?r2:x, hi=r2<x?x:r2; savedOld[na]=pc[lo][hi]; affected[na++]=lo*MAXN+hi; }
        long oldsum=0; for(int i=0;i<na;i++) oldsum+=savedOld[i];
        for(int i=0;i<k;i++){int c=cyc[i];int t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
        for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
        long newsum=0;
        for(int i=0;i<na;i++){int lo=affected[i]/MAXN,hi=affected[i]%MAXN; pc[lo][hi]=pcnt(lo,hi); newsum+=pc[lo][hi];}
        long delta=newsum-oldsum;
        int acc=(delta>=0)||(rndd()<exp((double)delta/T));
        if(acc){ total+=delta; if(total>best){best=total; save(outname);} }
        else {
            for(int i=0;i<k;i++){int c=cyc[i];int t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
            for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
            for(int i=0;i<na;i++){int lo=affected[i]/MAXN,hi=affected[i]%MAXN; pc[lo][hi]=savedOld[i];}
        }
    }
    printf("N=%d final best %ld\n",N,best);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 20
static int L[N][N], inv[N][N];
static int pc[N][N];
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
static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){ if(j)fprintf(f," "); fprintf(f,"%d",L[i][j]);} fprintf(f,"\n");}
    fclose(f);
}
static unsigned long rngs=88172645463325252ULL;
static inline unsigned long xr(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long)n); }
static inline double rndd(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static int mul(int x,int y){
    int a,b,sa,sb;
    if(x<10){a=x;sa=0;}else{a=x-10;sa=1;}
    if(y<10){b=y;sb=0;}else{b=y-10;sb=1;}
    if(!sa&&!sb) return (a+b)%10;
    if(!sa&&sb) return 10+((a+b)%10);
    if(sa&&!sb) return 10+((a-b+10)%10);
    return (a-b+10)%10;
}
static void makeD10(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=mul(i,j); }
static void makeCyclic(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N; }
static int loadfile(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return 0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
    fclose(f); return 1;
}
static void randLatin(void){
    // random Latin square: start with cyclic, apply random row-cycle swaps
    makeCyclic(); recompute();
    for(int t=0;t<3000;t++){
        int r1=rnd(N),r2=rnd(N); if(r1==r2)continue;
        int c0=rnd(N),k=0,cur=c0,cyc[N];
        do{ cyc[k++]=cur; cur=inv[r1][L[r2][cur]]; }while(cur!=c0&&k<N);
        for(int i=0;i<k;i++){int c=cyc[i];int t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
        for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
    }
}
static int affected[N*2]; 
static long savedOld[N*2];
int main(int argc,char**argv){
    int mode=argc>1?atoi(argv[1]):0;
    double T0=argc>2?atof(argv[2]):0.8;
    double T1=argc>3?atof(argv[3]):0.02;
    long iters=argc>4?atol(argv[4]):20000000;
    unsigned long seed=argc>5?(unsigned long)atol(argv[5]):(unsigned long)time(NULL);
    rngs^=seed*2654435761u+12345;
    if(mode==0) makeD10();
    else if(mode==1) makeCyclic();
    else if(mode==2) randLatin();
    else { if(!loadfile(argv[6])){printf("load fail\n");return 1;} }
    recompute();
    long best=total; save("/work/best2.txt");
    printf("start %ld\n",total); fflush(stdout);
    for(long it=0; it<iters; it++){
        double T=T0*pow(T1/T0,(double)it/(double)iters);
        int r1=rnd(N),r2=rnd(N); if(r1==r2) continue;
        int c0=rnd(N),k=0,cur=c0,cyc[N];
        do{ cyc[k++]=cur; cur=inv[r1][L[r2][cur]]; }while(cur!=c0&&k<N);
        // collect affected pairs (r1,x) and (r2,x)
        int na=0;
        for(int x=0;x<N;x++) if(x!=r1){ int lo=r1<x?r1:x, hi=r1<x?x:r1; savedOld[na]=pc[lo][hi]; affected[na++]=lo*N+hi; }
        for(int x=0;x<N;x++) if(x!=r2){ int lo=r2<x?r2:x, hi=r2<x?x:r2; savedOld[na]=pc[lo][hi]; affected[na++]=lo*N+hi; }
        long oldsum=0; for(int i=0;i<na;i++) oldsum+=savedOld[i];
        for(int i=0;i<k;i++){int c=cyc[i];int t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
        for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
        long newsum=0;
        for(int i=0;i<na;i++){int lo=affected[i]/N,hi=affected[i]%N; pc[lo][hi]=pcnt(lo,hi); newsum+=pc[lo][hi];}
        long delta=newsum-oldsum;
        int acc=(delta>=0)||(rndd()<exp((double)delta/T));
        if(acc){ total+=delta; if(total>best){best=total; save("/work/best2.txt"); printf("it %ld best %ld\n",it,best); fflush(stdout);} }
        else {
            for(int i=0;i<k;i++){int c=cyc[i];int t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
            for(int i=0;i<k;i++){int c=cyc[i]; inv[r1][L[r1][c]]=c; inv[r2][L[r2][c]]=c;}
            for(int i=0;i<na;i++){int lo=affected[i]/N,hi=affected[i]%N; pc[lo][hi]=savedOld[i];}
        }
    }
    long fl=0; for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)fl+=pcnt(i,j);
    printf("final tracked %ld real %ld best %ld\n",total,fl,best);
    return 0;
}

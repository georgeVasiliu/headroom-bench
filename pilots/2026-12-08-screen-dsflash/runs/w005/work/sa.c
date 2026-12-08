// intercalate maximizer: SA over Latin squares via two-row cycle switches
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 30
int n;
int L[MAXN][MAXN];
int pos_[MAXN][MAXN];
int rowscore[MAXN][MAXN];
long long total;

static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd64()>>11)*0x1.0p-53; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m); }

void buildpos(){
    for(int a=0;a<n;a++) for(int c=0;c<n;c++) pos_[a][L[a][c]]=c;
}
int pairscore(int a,int b){
    const int*pa=pos_[a]; const int*brow=L[b]; const int*arow=L[a];
    int k=0;
    for(int c=0;c<n;c++){ int c2=pa[brow[c]]; if(brow[c2]==arow[c]) k++; }
    return k>>1;
}
void fullscore(){
    total=0;
    for(int a=0;a<n;a++){ for(int b=a+1;b<n;b++){ int v=pairscore(a,b); rowscore[a][b]=rowscore[b][a]=v; total+=v; } rowscore[a][a]=0; }
}
long long rescore(int a,int b){
    for(int c=0;c<n;c++){ pos_[a][L[a][c]]=c; pos_[b][L[b][c]]=c; }
    long long old=0,nu=0;
    for(int r=0;r<n;r++) if(r!=a&&r!=b){ old+=rowscore[a][r]+rowscore[b][r]; }
    old+=rowscore[a][b];
    for(int r=0;r<n;r++) if(r!=a&&r!=b){ int v1=pairscore(a,r), v2=pairscore(b,r); rowscore[a][r]=rowscore[r][a]=v1; rowscore[b][r]=rowscore[r][b]=v2; nu+=v1+v2; }
    int v=pairscore(a,b); rowscore[a][b]=rowscore[b][a]=v; nu+=v;
    return nu-old;
}
int mark[MAXN], cyc[MAXN], movedCols[MAXN], nmoved;
void doMove(int a,int b){
    int sig[MAXN];
    for(int c=0;c<n;c++) pos_[a][L[a][c]]=c;
    for(int c=0;c<n;c++) sig[c]=pos_[a][L[b][c]];
    for(int c=0;c<n;c++) mark[c]=0;
    nmoved=0;
    for(int c=0;c<n;c++){
        if(mark[c]) continue;
        int len=0; int x=c;
        while(!mark[x]){ mark[x]=1; cyc[len++]=x; x=sig[x]; }
        if(rnd64()&1){ for(int i=0;i<len;i++){ int y=cyc[i]; movedCols[nmoved++]=y; int t=L[a][y]; L[a][y]=L[b][y]; L[b][y]=t; } }
    }
    if(nmoved==0){ // force one cycle
        int len=0; int x=0; while(1){ cyc[len++]=x; x=sig[x]; if(x==0)break; }
        for(int i=0;i<len;i++){ int y=cyc[i]; movedCols[nmoved++]=y; int t=L[a][y]; L[a][y]=L[b][y]; L[b][y]=t; }
    }
}
void undoMove(int a,int b){
    for(int i=0;i<nmoved;i++){ int y=movedCols[i]; int t=L[a][y]; L[a][y]=L[b][y]; L[b][y]=t; }
}
void isotopy(){
    int p[MAXN]; for(int i=0;i<n;i++)p[i]=i;
    for(int i=n-1;i>0;i--){int j=rndint(i+1); int t=p[i];p[i]=p[j];p[j]=t;}
    for(int a=0;a<n;a++)for(int c=0;c<n;c++)L[a][c]=p[L[a][c]];
    for(int i=n-1;i>0;i--){int j=rndint(i+1); for(int a=0;a<n;a++){int t=L[a][i];L[a][i]=L[a][j];L[a][j]=t;}}
}
void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int a=0;a<n;a++){for(int c=0;c<n;c++){fprintf(f,c?" %d":"%d",L[a][c]);}fprintf(f,"\n");}
    fclose(f);
}
void initCyclic(){ for(int a=0;a<n;a++)for(int c=0;c<n;c++)L[a][c]=(a+c)%n; }
void initRand(){
    int p[MAXN]; for(int i=0;i<n;i++)p[i]=i;
    for(int i=n-1;i>0;i--){int j=rndint(i+1);int t=p[i];p[i]=p[j];p[j]=t;}
    for(int a=0;a<n;a++)for(int c=0;c<n;c++)L[a][c]=(p[a]+c)%n;
    buildpos();
    for(int it=0;it<30000;it++){int a=rndint(n),b=rndint(n); if(a==b)continue; doMove(a,b);} 
    buildpos();
}
int main(int argc,char**argv){
    n=atoi(argv[1]);
    rs = strtoull(argv[2],0,10)*1000003ULL+12345ULL;
    double T0=atof(argv[3]), T1=atof(argv[4]);
    long long iters=atoll(argv[5]);
    int iso=atoi(argv[6]);
    const char*out=argv[7];
    int initmode=argc>8?atoi(argv[8]):0;
    if(initmode==0) initCyclic(); else initRand();
    buildpos(); fullscore();
    long long best=total;
    save(out);
    double T=T0;
    double cool=pow(T1/T0,1.0/(double)iters);
    for(long long it=0;it<iters;it++){
        int a=rndint(n),b=rndint(n); if(a==b){continue;}
        doMove(a,b);
        long long d=rescore(a,b);
        if(d>=0 || rnd01()<exp((double)d/T)){ total+=d; if(total>best){ best=total; save(out); } }
        else { undoMove(a,b); rescore(a,b); }
        T*=cool;
        if(iso && (it%iso)==0) isotopy();
    }
    printf("best %lld\n",best);
    return 0;
}

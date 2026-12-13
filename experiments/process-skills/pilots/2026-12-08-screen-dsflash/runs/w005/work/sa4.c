// intercalate maximizer v4: moves in random conjugates (row/col/symbol symmetric)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 32
int n;
int L[MAXN][MAXN], A[MAXN][MAXN], bestA[MAXN][MAXN], bestp[3];
int pos_[MAXN][MAXN];
int rowscore[MAXN][MAXN], oldRS[MAXN][MAXN];
long long total, best;
int pi[3], piinv[3];
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd64()>>11)*0x1.0p-53; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m); }
void buildpos(){ for(int a=0;a<n;a++) for(int c=0;c<n;c++) pos_[a][A[a][c]]=c; }
int pairscore(int a,int b){
    const int*pa=pos_[a]; const int*brow=A[b]; const int*arow=A[a];
    int k=0;
    for(int c=0;c<n;c++){ int c2=pa[brow[c]]; if(brow[c2]==arow[c]) k++; }
    return k>>1;
}
void fullscore(){
    total=0;
    for(int a=0;a<n;a++){ rowscore[a][a]=0; for(int b=a+1;b<n;b++){ int v=pairscore(a,b); rowscore[a][b]=rowscore[b][a]=v; total+=v; } }
}
long long rescore_set(int *rows,int k){
    for(int i=0;i<k;i++){int a=rows[i]; for(int c=0;c<n;c++) pos_[a][A[a][c]]=c;}
    long long nu=0;
    for(int i=0;i<k;i++){ int a=rows[i];
        for(int r=0;r<n;r++){ if(r==a) continue; int flag=0; for(int j=0;j<k;j++) if(rows[j]==r){flag=1;break;}
            if(flag && r<a) continue;
            int v=pairscore(a,r); rowscore[a][r]=rowscore[r][a]=v; nu+=v; }
        rowscore[a][a]=0; }
    return nu;
}
long long sum_set(int *rows,int k){
    long long s=0;
    for(int i=0;i<k;i++){ int a=rows[i];
        for(int r=0;r<n;r++){ if(r==a) continue; int flag=0; for(int j=0;j<k;j++) if(rows[j]==r){flag=1;break;}
            if(flag && r<a) continue; s+=oldRS[a][r]; } }
    return s;
}
int mark[MAXN], cyc[MAXN], movedCols[MAXN], nmoved;
void doMove2(int a,int b){
    int sig[MAXN];
    for(int c=0;c<n;c++) pos_[a][A[a][c]]=c;
    for(int c=0;c<n;c++) sig[c]=pos_[a][A[b][c]];
    for(int c=0;c<n;c++) mark[c]=0;
    nmoved=0;
    for(int c=0;c<n;c++){
        if(mark[c]) continue;
        int len=0; int x=c;
        while(!mark[x]){ mark[x]=1; cyc[len++]=x; x=sig[x]; }
        if(rnd64()&1){ for(int i=0;i<len;i++){ int y=cyc[i]; movedCols[nmoved++]=y; int t=A[a][y]; A[a][y]=A[b][y]; A[b][y]=t; } }
    }
    if(nmoved==0){ int len=0; int x=0; while(1){ cyc[len++]=x; x=sig[x]; if(x==0)break; }
        for(int i=0;i<len;i++){ int y=cyc[i]; movedCols[nmoved++]=y; int t=A[a][y]; A[a][y]=A[b][y]; A[b][y]=t; } }
}
void undoMove2(int a,int b){ for(int i=0;i<nmoved;i++){ int y=movedCols[i]; int t=A[a][y]; A[a][y]=A[b][y]; A[b][y]=t; } }
int orbitMark[MAXN];
void doMove3(int a,int b,int c){
    int s1[MAXN], s2[MAXN];
    for(int x=0;x<n;x++) pos_[a][A[a][x]]=x;
    for(int x=0;x<n;x++){ s1[x]=pos_[a][A[b][x]]; s2[x]=pos_[a][A[c][x]]; }
    for(int x=0;x<n;x++) orbitMark[x]=0;
    nmoved=0;
    for(int x=0;x<n;x++){
        if(orbitMark[x]) continue;
        int stack[MAXN], sp=0, orb[MAXN], on=0;
        stack[sp++]=x; orbitMark[x]=1;
        while(sp){ int y=stack[--sp]; orb[on++]=y;
            int z1=s1[y], z2=s2[y];
            if(!orbitMark[z1]){orbitMark[z1]=1;stack[sp++]=z1;}
            if(!orbitMark[z2]){orbitMark[z2]=1;stack[sp++]=z2;} }
        if(rnd64()&1){ for(int i=0;i<on;i++){ int y=orb[i]; movedCols[nmoved++]=y;
            int ta=A[a][y], tb=A[b][y], tc=A[c][y]; A[a][y]=tc; A[b][y]=ta; A[c][y]=tb; } }
    }
    if(nmoved==0){ int stack[MAXN], sp=0, orb[MAXN], on=0;
        for(int q=0;q<n;q++) orbitMark[q]=0;
        stack[sp++]=0; orbitMark[0]=1;
        while(sp){ int y=stack[--sp]; orb[on++]=y; int z1=s1[y], z2=s2[y];
            if(!orbitMark[z1]){orbitMark[z1]=1;stack[sp++]=z1;}
            if(!orbitMark[z2]){orbitMark[z2]=1;stack[sp++]=z2;} }
        for(int i=0;i<on;i++){ int y=orb[i]; movedCols[nmoved++]=y;
            int ta=A[a][y], tb=A[b][y], tc=A[c][y]; A[a][y]=tc; A[b][y]=ta; A[c][y]=tb; } }
}
void undoMove3(int a,int b,int c){ for(int i=0;i<nmoved;i++){ int y=movedCols[i];
        int ta=A[a][y], tb=A[b][y], tc=A[c][y]; A[a][y]=tb; A[b][y]=tc; A[c][y]=ta; } }
void cj(int dst[MAXN][MAXN], int src[MAXN][MAXN], int *p){
    for(int r=0;r<n;r++)for(int c=0;c<n;c++){ int x[3]; x[0]=r;x[1]=c;x[2]=src[r][c];
        dst[x[p[0]]][x[p[1]]]=x[p[2]]; }
}
int main(int argc,char**argv){
    n=atoi(argv[1]); rs=strtoull(argv[2],0,10)*1000003ULL+987654321ULL;
    long long iters=atoll(argv[3]); int blocks=atoi(argv[4]);
    double Tstart=atof(argv[5]), Tend=atof(argv[6]);
    int p3=atoi(argv[7]); const char*out=argv[8];
    int initmode=atoi(argv[9]); const char*infile=argc>10?argv[10]:"";
    if(initmode==0){ for(int a=0;a<n;a++)for(int c=0;c<n;c++)L[a][c]=(a+c)%n; }
    else { FILE*f=fopen(infile,"r"); if(!f){fprintf(stderr,"no file\n");return 1;}
        for(int a=0;a<n;a++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[a][c])!=1){fprintf(stderr,"bad file\n");return 1;} fclose(f); }
    pi[0]=0;pi[1]=1;pi[2]=2; piinv[0]=0;piinv[1]=1;piinv[2]=2;
    memcpy(A,L,sizeof(L)); buildpos(); fullscore();
    best=total; memcpy(bestA,A,sizeof(A)); bestp[0]=0;bestp[1]=1;bestp[2]=2;
    for(int bl=0;bl<blocks;bl++){
        if(bl>0){
            cj(L,A,piinv);            // recover master L
            int q[3]={0,1,2};
            if(rnd64()&1){ for(int i=2;i>0;i--){int j=rndint(i+1); int t=q[i];q[i]=q[j];q[j]=t;} }
            pi[0]=q[0];pi[1]=q[1];pi[2]=q[2];
            for(int i=0;i<3;i++) piinv[pi[i]]=i;
            cj(A,L,pi);
            buildpos(); fullscore();
        }
        double T=Tstart, cool=pow(Tend/Tstart,1.0/(double)iters);
        for(long long it=0;it<iters;it++){
            memcpy(oldRS,rowscore,sizeof(rowscore));
            int k,rows[3];
            if((int)(rnd64()%100)<p3){
                int a=rndint(n),b=rndint(n),c=rndint(n);
                if(a==b||b==c||a==c){continue;}
                doMove3(a,b,c); k=3; rows[0]=a;rows[1]=b;rows[2]=c;
            } else {
                int a=rndint(n),b=rndint(n); if(a==b){continue;}
                doMove2(a,b); k=2; rows[0]=a;rows[1]=b;
            }
            long long d=rescore_set(rows,k)-sum_set(rows,k);
            if(d>=0 || rnd01()<exp((double)d/T)){ total+=d;
                if(total>best){ best=total; memcpy(bestA,A,sizeof(A)); bestp[0]=pi[0];bestp[1]=pi[1];bestp[2]=pi[2]; } }
            else { if(k==2) undoMove2(rows[0],rows[1]); else undoMove3(rows[0],rows[1],rows[2]);
                   memcpy(rowscore,oldRS,sizeof(rowscore)); }
            T*=cool;
        }
    }
    int bp2[3]; for(int i=0;i<3;i++) bp2[bestp[i]]=i;
    cj(L,bestA,bp2);
    FILE*f=fopen(out,"w");
    for(int a=0;a<n;a++){for(int c=0;c<n;c++){fprintf(f,c?" %d":"%d",L[a][c]);}fprintf(f,"\n");}
    fclose(f);
    printf("best %lld\n",best);
    return 0;
}

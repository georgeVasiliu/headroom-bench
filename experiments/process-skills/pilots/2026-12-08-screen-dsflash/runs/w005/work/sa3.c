// intercalate maximizer v3: 2-row and 3-row cycle switches
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 32
int n;
int L[MAXN][MAXN];
int pos_[MAXN][MAXN];
int rowscore[MAXN][MAXN], oldRS[MAXN][MAXN];
long long total;

static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (rnd64()>>11)*0x1.0p-53; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m); }

void buildpos(){ for(int a=0;a<n;a++) for(int c=0;c<n;c++) pos_[a][L[a][c]]=c; }
int pairscore(int a,int b){
    const int*pa=pos_[a]; const int*brow=L[b]; const int*arow=L[a];
    int k=0;
    for(int c=0;c<n;c++){ int c2=pa[brow[c]]; if(brow[c2]==arow[c]) k++; }
    return k>>1;
}
void fullscore(){
    total=0;
    for(int a=0;a<n;a++){ rowscore[a][a]=0; for(int b=a+1;b<n;b++){ int v=pairscore(a,b); rowscore[a][b]=rowscore[b][a]=v; total+=v; } }
}
// rescore all pairs touching rows in set
long long rescore_set(int *rows,int k){
    for(int i=0;i<k;i++){int a=rows[i]; for(int c=0;c<n;c++) pos_[a][L[a][c]]=c;}
    long long nu=0;
    for(int i=0;i<k;i++){ int a=rows[i];
        for(int r=0;r<n;r++){ if(r==a) continue; int flag=0; for(int j=0;j<k;j++) if(rows[j]==r){flag=1;break;}
            if(flag && r<a) continue;
            int v=pairscore(a,r); rowscore[a][r]=rowscore[r][a]=v; nu+=v; }
        rowscore[a][a]=0;
    }
    return nu; // caller computes old from oldRS
}
long long sum_set(int *rows,int k){
    long long s=0;
    for(int i=0;i<k;i++){ int a=rows[i];
        for(int r=0;r<n;r++){ if(r==a) continue; int flag=0; for(int j=0;j<k;j++) if(rows[j]==r){flag=1;break;}
            if(flag && r<a) continue;
            s+=oldRS[a][r]; } }
    return s;
}
int mark[MAXN], cyc[MAXN], movedCols[MAXN], nmoved, movRows[3];
void doMove2(int a,int b){
    int sig[MAXN];
    for(int c=0;c<n;c++) pos_[a][L[a][c]]=c;
    for(int c=0;c<n;c++) sig[c]=pos_[a][L[b][c]];
    for(int c=0;c<n;c++) mark[c]=0;
    nmoved=0; movRows[0]=a; movRows[1]=b;
    for(int c=0;c<n;c++){
        if(mark[c]) continue;
        int len=0; int x=c;
        while(!mark[x]){ mark[x]=1; cyc[len++]=x; x=sig[x]; }
        if(rnd64()&1){ for(int i=0;i<len;i++){ int y=cyc[i]; movedCols[nmoved++]=y; int t=L[a][y]; L[a][y]=L[b][y]; L[b][y]=t; } }
    }
    if(nmoved==0){ int len=0; int x=0; while(1){ cyc[len++]=x; x=sig[x]; if(x==0)break; }
        for(int i=0;i<len;i++){ int y=cyc[i]; movedCols[nmoved++]=y; int t=L[a][y]; L[a][y]=L[b][y]; L[b][y]=t; } }
}
void undoMove2(int a,int b){
    for(int i=0;i<nmoved;i++){ int y=movedCols[i]; int t=L[a][y]; L[a][y]=L[b][y]; L[b][y]=t; }
}
// 3-row cyclic shift on union of orbits of <s1,s2>
int orbitMark[MAXN];
void doMove3(int a,int b,int c){
    int s1[MAXN], s2[MAXN];
    for(int x=0;x<n;x++) pos_[a][L[a][x]]=x;
    for(int x=0;x<n;x++){ s1[x]=pos_[a][L[b][x]]; s2[x]=pos_[a][L[c][x]]; }
    for(int x=0;x<n;x++) orbitMark[x]=0;
    nmoved=0; movRows[0]=a; movRows[1]=b; movRows[2]=c;
    for(int x=0;x<n;x++){
        if(orbitMark[x]) continue;
        // BFS orbit
        int stack[MAXN], sp=0, orb[MAXN], on=0;
        stack[sp++]=x; orbitMark[x]=1;
        while(sp){ int y=stack[--sp]; orb[on++]=y;
            int z1=s1[y], z2=s2[y];
            if(!orbitMark[z1]){orbitMark[z1]=1;stack[sp++]=z1;}
            if(!orbitMark[z2]){orbitMark[z2]=1;stack[sp++]=z2;}
        }
        if(rnd64()&1){
            for(int i=0;i<on;i++){ int y=orb[i]; movedCols[nmoved++]=y;
                int ta=L[a][y], tb=L[b][y], tc=L[c][y];
                L[a][y]=tc; L[b][y]=ta; L[c][y]=tb; }
        }
    }
    if(nmoved==0){ // rotate whole square rows? force one orbit
        int stack[MAXN], sp=0, orb[MAXN], on=0; int x=0;
        for(int q=0;q<n;q++) orbitMark[q]=0;
        stack[sp++]=0; orbitMark[0]=1;
        while(sp){ int y=stack[--sp]; orb[on++]=y;
            int z1=s1[y], z2=s2[y];
            if(!orbitMark[z1]){orbitMark[z1]=1;stack[sp++]=z1;}
            if(!orbitMark[z2]){orbitMark[z2]=1;stack[sp++]=z2;} }
        for(int i=0;i<on;i++){ int y=orb[i]; movedCols[nmoved++]=y;
            int ta=L[a][y], tb=L[b][y], tc=L[c][y];
            L[a][y]=tc; L[b][y]=ta; L[c][y]=tb; }
    }
}
void undoMove3(int a,int b,int c){
    for(int i=0;i<nmoved;i++){ int y=movedCols[i];
        int ta=L[a][y], tb=L[b][y], tc=L[c][y];
        L[a][y]=tb; L[b][y]=tc; L[c][y]=ta; }
}
void isotopy(){
    int p[MAXN]; for(int i=0;i<n;i++)p[i]=i;
    for(int i=n-1;i>0;i--){int j=rndint(i+1); int t=p[i];p[i]=p[j];p[j]=t;}
    for(int a=0;a<n;a++)for(int c=0;c<n;c++)L[a][c]=p[L[a][c]];
    for(int i=n-1;i>0;i--){int j=rndint(i+1); for(int a=0;a<n;a++){int t=L[a][i];L[a][i]=L[a][j];L[a][j]=t;}}
    for(int i=n-1;i>0;i--){int j=rndint(i+1); for(int c=0;c<n;c++){int t=L[i][c];L[i][c]=L[j][c];L[j][c]=t;}}
    buildpos(); fullscore();
}
void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int a=0;a<n;a++){for(int c=0;c<n;c++){fprintf(f,c?" %d":"%d",L[a][c]);}fprintf(f,"\n");}
    fclose(f);
}
void initCyclic(){ for(int a=0;a<n;a++)for(int c=0;c<n;c++)L[a][c]=(a+c)%n; }
int loadFile(const char*p){
    FILE*f=fopen(p,"r"); if(!f) return 0;
    for(int a=0;a<n;a++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[a][c])!=1){fclose(f);return 0;}
    fclose(f); return 1;
}
int main(int argc,char**argv){
    n=atoi(argv[1]);
    rs = strtoull(argv[2],0,10)*1000003ULL+987654321ULL;
    double T0=atof(argv[3]), T1=atof(argv[4]);
    long long iters=atoll(argv[5]);
    int iso=atoi(argv[6]);
    const char*out=argv[7];
    int initmode=atoi(argv[8]);
    const char*infile=argc>9?argv[9]:"";
    int nmixt=atoi(argc>10?argv[10]:"0");
    int rounds=atoi(argc>11?argv[11]:"1");
    int p3=atoi(argc>12?argv[12]:"50"); // percent 3-row moves
    if(initmode==0) initCyclic();
    else if(initmode==1){ initCyclic(); buildpos(); for(int it=0;it<nmixt;it++){int a=rndint(n),b=rndint(n); if(a==b)continue; doMove2(a,b);} }
    else { if(!loadFile(infile)){fprintf(stderr,"load failed\n");return 1;} }
    if(initmode!=1 && nmixt>0){ buildpos(); for(int it=0;it<nmixt;it++){int a=rndint(n),b=rndint(n); if(a==b)continue; doMove2(a,b);} }
    buildpos(); fullscore();
    long long best=total;
    save(out);
    for(int rd=0;rd<rounds;rd++){
        double T=T0;
        double cool=pow(T1/T,1.0/(double)iters);
        for(long long it=0;it<iters;it++){
            memcpy(oldRS,rowscore,sizeof(rowscore));
            int k,rows[3];
            if((int)(rnd64()%100)<p3){
                int a=rndint(n),b=rndint(n),c=rndint(n);
                if(a==b||b==c||a==c){continue;}
                doMove3(a,b,c); k=3; rows[0]=a;rows[1]=b;rows[2]=c;
            } else {
                int a=rndint(n),b=rndint(n); if(a==b)continue;
                doMove2(a,b); k=2; rows[0]=a;rows[1]=b;
            }
            int savedRows[3]; for(int i=0;i<k;i++)savedRows[i]=rows[i];
            long long oldsum=sum_set(savedRows,k);
            long long newsum=rescore_set(savedRows,k);
            long long d=newsum-oldsum;
            if(d>=0 || rnd01()<exp((double)d/T)){ total+=d; if(total>best){ best=total; save(out); } }
            else { if(k==2) undoMove2(savedRows[0],savedRows[1]); else undoMove3(savedRows[0],savedRows[1],savedRows[2]);
                   memcpy(rowscore,oldRS,sizeof(rowscore)); }
            T*=cool;
            if(iso && (it%iso)==0) isotopy();
        }
        fprintf(stderr,"round %d total %lld best %lld\n",rd,total,best);
    }
    printf("best %lld\n",best);
    return 0;
}

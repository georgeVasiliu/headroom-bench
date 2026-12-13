#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 20
typedef unsigned long long u64;
static u64 rngstate;
static inline u64 rnd(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int n){ return (int)(rnd()%(u64)n); }

int L[N][N];
int T[N][N]; /* t[i][j] */
int total;

int tpair(int i,int j){
    /* sigma[a] = symbol in row j at the column where row i has a */
    static int sig[N], col[N];
    for(int c=0;c<N;c++) col[L[i][c]]=c;
    for(int a=0;a<N;a++) sig[a]=L[j][col[a]];
    int cnt=0;
    for(int a=0;a<N;a++){ if(sig[a]!=a && sig[sig[a]]==a && a<sig[a]) cnt++; }
    return cnt;
}
void recompute(void){
    total=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++){T[i][j]=tpair(i,j);total+=T[i][j];}
}
void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){fprintf(f,"%d%c",L[i][j],j==N-1?'\n':' ');}}
    fclose(f);
}
int load(const char*path){
    FILE*f=fopen(path,"r"); if(!f) return 0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(fscanf(f,"%d",&L[i][j])!=1){fclose(f);return 0;}
    fclose(f); return 1;
}

/* apply cycle move on rows i<j. Returns delta. */
static int cyc[N], cols[N];
int try_move(int i,int j,int *bestdelta){
    /* build sigma */
    static int sig[N], coli[N];
    for(int c=0;c<N;c++) coli[L[i][c]]=c;
    for(int a=0;a<N;a++) sig[a]=L[j][coli[a]];
    int a0=rndint(N);
    int k=0, a=a0;
    do { cyc[k++]=a; a=sig[a]; } while(a!=a0 && k<N);
    if(k<2) return 0;
    /* columns of cycle */
    for(int m=0;m<k;m++) cols[m]=coli[cyc[m]];
    int s=rndint(k);
    int d=1+rndint(k-1);
    /* save old rows values at those columns */
    static int oldi[N], oldj[N];
    for(int m=0;m<k;m++){ oldi[m]=L[i][cols[m]]; oldj[m]=L[j][cols[m]]; }
    /* old contributions */
    int oldsum=0;
    for(int x=0;x<N;x++){ if(x!=i&&x!=j){ oldsum+=T[x<i?x:i][x<i?i:x]+T[x<j?x:j][x<j?j:x]; } }
    oldsum+=T[i][j];
    /* apply */
    for(int m=0;m<k;m++){ L[i][cols[m]]=cyc[(m+s)%k]; L[j][cols[m]]=cyc[(m+s+d)%k]; }
    /* new contributions */
    int newsum=0;
    for(int x=0;x<N;x++){ if(x!=i&&x!=j){ newsum+=tpair(x,i)+tpair(x,j); } }
    newsum+=tpair(i,j);
    int delta=newsum-oldsum;
    *bestdelta=delta;
    /* if not accepted, revert outside */
    return 1;
}
void undo_move(int i,int j,int k,int*s_cols,int*oi,int*oj){
    for(int m=0;m<k;m++){ L[i][s_cols[m]]=oi[m]; L[j][s_cols[m]]=oj[m]; }
}
void apply_commit(int i,int j){
    for(int x=0;x<N;x++){ if(x!=i&&x!=j){ int a=x<i?x:i,b=x<i?i:x; T[a][b]=tpair(a,b); int c=x<j?x:j,e=x<j?j:x; T[c][e]=tpair(c,e);} }
    T[i][j]=tpair(i,j);
    total=0; for(int p=0;p<N;p++)for(int q=p+1;q<N;q++) total+=T[p][q];
}
/* global vars for move bookkeeping */
static int mv_k, mv_cols[N], mv_oi[N], mv_oj[N], mv_i, mv_j;

int main(int argc,char**argv){
    rngstate = argc>2? strtoull(argv[2],0,10) : 12345;
    const char*init = argc>1? argv[1] : "cyclic";
    if(strcmp(init,"file")==0){ if(!load("start.txt")){fprintf(stderr,"no start\n");return 1;} }
    else if(strcmp(init,"cyclic")==0){ for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N; }
    else if(strcmp(init,"rand")==0){
        for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
        /* randomize by random row/col/symbol permutations then some switches */
        int p[N]; for(int i=0;i<N;i++)p[i]=i;
        for(int i=N-1;i>0;i--){int r=rndint(i+1);int t=p[i];p[i]=p[r];p[r]=t;}
        int q[N]; for(int i=0;i<N;i++)q[i]=i;
        for(int i=N-1;i>0;i--){int r=rndint(i+1);int t=q[i];q[i]=q[r];q[r]=t;}
        int s[N]; for(int i=0;i<N;i++)s[i]=i;
        for(int i=N-1;i>0;i--){int r=rndint(i+1);int t=s[i];s[i]=s[r];s[r]=t;}
        int M[N][N];
        for(int i=0;i<N;i++)for(int j=0;j<N;j++) M[p[i]][q[j]]=s[L[i][j]];
        memcpy(L,M,sizeof(M));
        /* random switches to scramble */
        for(int it=0;it<20000;it++){
            int i=rndint(N), j=rndint(N); if(i==j) continue;
            int c1=rndint(N),c2=rndint(N); if(c1==c2) continue;
            int a=L[i][c1],b=L[i][c2],c=L[j][c1],d=L[j][c2];
            if(a==d&&b==c){ continue; }
            /* only do valid latin-preserving? do nothing: just keep simple scrambler below */
            (void)0;
        }
    }
    recompute();
    fprintf(stderr,"init total=%d\n",total);
    /* simulated annealing */
    int best=total;
    save("cur.txt");
    long long iters = argc>3? atoll(argv[3]) : 2000000;
    double T0 = argc>4? atof(argv[4]) : 3.0;
    double T1 = 0.02;
    for(long long it=0; it<iters; it++){
        double frac=(double)it/(double)iters;
        double temp=T0*pow(T1/T0,frac);
        int i=rndint(N), j=rndint(N); if(i==j) continue; if(i>j){int t=i;i=j;j=t;}
        int delta;
        /* rebuild move inline for bookkeeping */
        static int sig[N], coli[N];
        for(int c=0;c<N;c++) coli[L[i][c]]=c;
        for(int a=0;a<N;a++) sig[a]=L[j][coli[a]];
        int a0=rndint(N); int k=0,a=a0;
        do{ mv_cols[k]=coli[a]; mv_k=k+1; cyc[k]=a; k++; a=sig[a]; } while(a!=a0&&k<N);
        if(k<2) continue;
        mv_k=k; mv_i=i; mv_j=j;
        for(int m=0;m<k;m++){ mv_oi[m]=L[i][mv_cols[m]]; mv_oj[m]=L[j][mv_cols[m]]; }
        int oldsum=0;
        for(int x=0;x<N;x++){ if(x!=i&&x!=j){ int p=x<i?x:i,q=x<i?i:x; oldsum+=T[p][q]; int r=x<j?x:j,s2=x<j?j:x; oldsum+=T[r][s2]; } }
        oldsum+=T[i][j];
        int s=rndint(k); int d=1+rndint(k-1);
        for(int m=0;m<k;m++){ L[i][mv_cols[m]]=cyc[(m+s)%k]; L[j][mv_cols[m]]=cyc[(m+s+d)%k]; }
        int newsum=0;
        for(int x=0;x<N;x++){ if(x!=i&&x!=j){ newsum+=tpair(x,i)+tpair(x,j); } }
        newsum+=tpair(i,j);
        delta=newsum-oldsum;
        int accept = (delta>=0);
        if(!accept){ double u=(double)(rnd()>>11)/9007199254740992.0; if(u<exp((double)delta/temp)) accept=1; }
        if(accept){
            for(int x=0;x<N;x++){ if(x!=i&&x!=j){ int p=x<i?x:i,q=x<i?i:x; T[p][q]=tpair(p,q); int r=x<j?x:j,s2=x<j?j:x; T[r][s2]=tpair(r,s2);} }
            T[i][j]=tpair(i,j);
            total+=delta;
            if(total>best){ best=total; save("solution.txt"); fprintf(stderr,"it=%lld best=%d\n",it,best); }
        } else {
            for(int m=0;m<k;m++){ L[i][mv_cols[m]]=mv_oi[m]; L[j][mv_cols[m]]=mv_oj[m]; }
        }
    }
    fprintf(stderr,"final total=%d best=%d\n",total,best);
    return 0;
}

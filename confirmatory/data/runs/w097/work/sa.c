#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 20
static int L[N][N], T[N][N], best[N][N];
static long long bestScore=0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rnd(int n){ return (int)(xr()%(unsigned)n);}
static inline double rndd(){ return (xr()>>11)*(1.0/9007199254740992.0);}

static inline int contrib(int i,int j){
    int pos[N],c,s,t,cnt=0;
    for(c=0;c<N;c++) pos[L[i][c]]=c;
    for(s=0;s<N;s++){ t=L[j][pos[s]]; if(t!=s && L[j][pos[t]]==s) cnt++; }
    return cnt>>1;
}
static long long fullscore(){
    long long t=0; int i,j;
    for(i=0;i<N;i++)for(j=i+1;j<N;j++) t+=contrib(i,j);
    return t;
}
static void transpose(int dst[N][N], int src[N][N]){ int i,j; for(i=0;i<N;i++)for(j=0;j<N;j++) dst[j][i]=src[i][j]; }

static void savebest(){
    FILE*f=fopen("best.txt","w"); int i,j;
    for(i=0;i<N;i++){ for(j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",best[i][j]); } fputc('\n',f);} fclose(f);
    FILE*g=fopen("bestscore.txt","w"); fprintf(g,"%lld\n",bestScore); fclose(g);
}

int main(int argc,char**argv){
    int iters = argc>1? atoi(argv[1]) : 5000000;
    double T0 = argc>2? atof(argv[2]) : 8.0;
    double T1 = argc>3? atof(argv[3]) : 0.05;
    int restart = argc>4? atoi(argv[4]) : 0;
    const char* init = argc>5? argv[5] : "d20.txt";
    rs ^= (unsigned long long)(restart*2654435761u+12345);
    int i,j,c;
    // load
    FILE*f=fopen(init,"r");
    if(!f){ printf("no init\n"); return 1;}
    for(i=0;i<N;i++)for(j=0;j<N;j++){ if(fscanf(f,"%d",&L[i][j])!=1){printf("bad\n");return 1;} }
    fclose(f);
    transpose(T,L);
    long long cur=fullscore();
    memcpy(best,L,sizeof(L)); bestScore=cur;
    // occasional random relabel to diversify on restarts
    if(restart>0){
        // random row permutation, col permutation, symbol permutation
        int p[N]; for(i=0;i<N;i++)p[i]=i;
        for(i=N-1;i>0;i--){int k=rnd(i+1); int tmp=p[i];p[i]=p[k];p[k]=tmp;}
        int tmp[N][N];
        for(i=0;i<N;i++)for(j=0;j<N;j++) tmp[i][j]=L[p[i]][j];
        memcpy(L,tmp,sizeof(L));
        for(i=0;i<N;i++){int q[N];for(j=0;j<N;j++)q[j]=j;for(j=N-1;j>0;j--){int k=rnd(j+1);int tt=q[j];q[j]=q[k];q[k]=tt;}
            for(j=0;j<N;j++) tmp[i][j]=L[i][q[j]]; }
        memcpy(L,tmp,sizeof(L));
        int sp[N]; for(i=0;i<N;i++)sp[i]=i; for(i=N-1;i>0;i--){int k=rnd(i+1);int tt=sp[i];sp[i]=sp[k];sp[k]=tt;}
        for(i=0;i<N;i++)for(j=0;j<N;j++) L[i][j]=sp[L[i][j]];
        transpose(T,L);
        cur=fullscore();
    }
    double Tcur=T0;
    double cool=pow(T1/T0, 1.0/(double)iters);
    int cyc[N][N], cycLen[N], ncyc;
    int inS[N];
    for(int it=0; it<iters; it++){
        Tcur*=cool;
        int isCol = (rnd(4)==0);
        int A[N][N];
        if(isCol){ transpose(A,L); memcpy(L,A,sizeof(A)); }
        int i1=rnd(N), i2=rnd(N);
        if(i1==i2){ i2=(i1+1+rnd(N-1))%N; }
        // sigma(c) = pos_{i2}[L[i1][c]]
        int pos[N]; for(c=0;c<N;c++) pos[L[i2][c]]=c;
        int sig[N]; for(c=0;c<N;c++) sig[c]=pos[L[i1][c]];
        // decompose cycles
        int seen[N]; for(c=0;c<N;c++) seen[c]=0;
        ncyc=0;
        for(c=0;c<N;c++){ if(!seen[c]){ int len=0,x=c; while(!seen[x]){ seen[x]=1; cyc[ncyc][len++]=x; x=sig[x]; } cycLen[ncyc]=len; ncyc++; } }
        // pick subset
        int ns=0; for(c=0;c<N;c++) inS[c]=0;
        int any=0;
        for(int k=0;k<ncyc;k++){ if(cycLen[k]>=2 && (rnd(2)==0)){ any=1; for(int q=0;q<cycLen[k];q++) inS[cyc[k][q]]=1; ns+=cycLen[k]; } }
        if(!any){ // force pick a random cycle of len>=2
            int cnt=0; int cand[N]; for(int k=0;k<ncyc;k++) if(cycLen[k]>=2) cand[cnt++]=k;
            if(cnt==0){ if(isCol){transpose(A,L);memcpy(L,A,sizeof(A));} continue; }
            int k=cand[rnd(cnt)]; for(int q=0;q<cycLen[k];q++) inS[cyc[k][q]]=1; ns=cycLen[k];
        }
        // compute old contribution for affected pairs
        long long oldc=0, newc=0;
        for(int k=0;k<N;k++){ if(k!=i1) oldc+=contrib(i1,k); if(k!=i2) oldc+=contrib(i2,k); }
        // apply swap
        for(c=0;c<N;c++) if(inS[c]){ int t=L[i1][c]; L[i1][c]=L[i2][c]; L[i2][c]=t; }
        for(c=0;c<N;c++) if(inS[c]){ int t=T[c][i1]; T[c][i1]=T[c][i2]; T[c][i2]=t; }
        for(int k=0;k<N;k++){ if(k!=i1) newc+=contrib(i1,k); if(k!=i2) newc+=contrib(i2,k); }
        long long delta=newc-oldc;
        int accept = (delta>=0) || (rndd() < exp((double)delta/Tcur));
        if(accept){ cur+=delta; if(cur>bestScore){ bestScore=cur; memcpy(best,L,sizeof(L)); } }
        else { for(c=0;c<N;c++) if(inS[c]){ int t=L[i1][c]; L[i1][c]=L[i2][c]; L[i2][c]=t; }
               for(c=0;c<N;c++) if(inS[c]){ int t=T[c][i1]; T[c][i1]=T[c][i2]; T[c][i2]=t; } }
        if(isCol){ transpose(A,L); memcpy(L,A,sizeof(A)); }
    }
    // final polish: greedy descent
    printf("restart %d final %lld best %lld\n",restart,cur,bestScore);
    savebest();
    return 0;
}

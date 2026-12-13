#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 20
static int N;
static int L[MAXN][MAXN];
static int pos[MAXN*MAXN];

static int countAll(void){
    int tot=0;
    for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
        int *a=L[r1],*b=L[r2];
        for(int c=0;c<N;c++)pos[a[c]*N+b[c]]=c+1;
        for(int c=0;c<N;c++){int p=pos[b[c]*N+a[c]];if(p&&p-1>c)tot++;}
        for(int c=0;c<N;c++)pos[a[c]*N+b[c]]=0;
    }
    return tot;
}
static void printL(FILE*f,int (*M)[MAXN]){
    for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,j?" %d":"%d",M[i][j]);fprintf(f,"\n");}
}
/* random latin square via backtracking row by row */
static int bt(int r){
    if(r==N)return 1;
    int used[MAXN];memset(used,0,sizeof used);
    for(int rr=0;rr<r;rr++)used[L[rr][0]]=0;
    /* column availability */
    int avail[MAXN][1];
    int perm[MAXN];for(int i=0;i<N;i++)perm[i]=i;
    for(int i=N-1;i>0;i--){int j=rand()%(i+1);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    /* greedy assign using perm */
    int colused[MAXN][MAXN]; /* not used */
    static int colhas[MAXN][MAXN];
    /* we recompute colhas from current L rows 0..r-1 */
    for(int c=0;c<N;c++)for(int v=0;v<N;v++)colhas[c][v]=0;
    for(int rr=0;rr<r;rr++)for(int c=0;c<N;c++)colhas[c][L[rr][c]]=1;
    int rowsel[MAXN];
    int cnt=0;
    /* try to find perfect matching row->symbol by simple backtracking (N small) */
    int usedSym[MAXN];memset(usedSym,0,sizeof usedSym);
    int colord[MAXN];for(int c=0;c<N;c++)colord[c]=c;
    /* recursive matching */
    int assign(int c,int *usedSym){
        if(c==N)return 1;
        int cc=colord[c];
        for(int k=0;k<N;k++){int v=perm[k];
            if(!usedSym[v]&&!colhas[cc][v]){usedSym[v]=1;rowsel[cc]=v;
                if(assign(c+1,usedSym))return 1;usedSym[v]=0;}}
        return 0;
    }
    if(!assign(0,usedSym))return 0;
    for(int c=0;c<N;c++)L[r][c]=rowsel[c];
    if(bt(r+1))return 1;
    return 0;
}
static int cyclemove(int r1,int r2,int minlen,int maxlen){
    int tau[MAXN]; static int vis[MAXN]; static int posb[MAXN];
    int *a=L[r1],*b=L[r2];
    for(int c=0;c<N;c++)posb[b[c]]=c;
    for(int c=0;c<N;c++)tau[c]=posb[a[c]];
    static int cyc[MAXN][MAXN]; int len[MAXN],nc=0;
    memset(vis,0,sizeof vis);
    for(int s=0;s<N;s++) if(!vis[s]){
        int c=s,k=0;int tmp[MAXN];
        while(!vis[c]){vis[c]=1;tmp[k++]=c;c=tau[c];}
        if(k>=minlen&&k<=maxlen){memcpy(cyc[nc],tmp,sizeof(int)*k);len[nc]=k;nc++;}
    }
    if(!nc)return 0;
    int which=rand()%nc;
    for(int i=0;i<len[which];i++){int c=cyc[which][i];int t=a[c];a[c]=b[c];b[c]=t;}
    return 1;
}
static int colcyclemove(int c1,int c2,int minlen,int maxlen){
    int tau[MAXN]; static int vis[MAXN]; static int posb[MAXN];
    for(int r=0;r<N;r++)posb[L[r][c2]]=r;
    for(int r=0;r<N;r++)tau[r]=posb[L[r][c1]];
    static int cyc[MAXN][MAXN]; int len[MAXN],nc=0;
    memset(vis,0,sizeof vis);
    for(int s=0;s<N;s++) if(!vis[s]){
        int r=s,k=0;int tmp[MAXN];
        while(!vis[r]){vis[r]=1;tmp[k++]=r;r=tau[r];}
        if(k>=minlen&&k<=maxlen){memcpy(cyc[nc],tmp,sizeof(int)*k);len[nc]=k;nc++;}
    }
    if(!nc)return 0;
    int which=rand()%nc;
    for(int i=0;i<len[which];i++){int r=cyc[which][i];int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
    return 1;
}
int main(int argc,char**argv){
    N=atoi(argv[1]); unsigned seed=atoi(argv[2]); long iters=atol(argv[3]);
    double T=atof(argv[4]), lam=atof(argv[5]); int mode=atoi(argv[6]);
    const char*out=argc>7?argv[7]:"best.txt";
    srand(seed);
    if(mode==0){
        /* cyclic group */
        for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
    } else if(mode==1){
        memset(L,0,sizeof L); if(!bt(0)){printf("rand fail\n");return 1;}
    } else if(mode==2){
        /* dihedral-like if N even */
        int m=N/2;
        for(int x=0;x<N;x++)for(int y=0;y<N;y++){
            int xe=x/m,xi=x%m,ye=y/m,yi=y%m;int re,ri;
            if(xe==0&&ye==0){re=0;ri=(xi+yi)%m;}
            else if(xe==0&&ye==1){re=1;ri=(xi+yi)%m;}
            else if(xe==1&&ye==0){re=1;ri=(xi-yi+m)%m;}
            else{re=0;ri=(xi-yi+m)%m;}
            L[x][y]=re*m+ri;}
    }
    int cnt=countAll(),best=cnt; static int bestL[MAXN][MAXN]; memcpy(bestL,L,sizeof L);
    printf("start %d\n",cnt);
    int minlen = argc>8?atoi(argv[8]):3;
    for(long it=0;it<iters;it++){
        int saved[MAXN][MAXN];
        if(rand()%2){
            int r1=rand()%N,r2=rand()%N; if(r1==r2){continue;}
            memcpy(saved[0],L[r1],sizeof(int)*N);memcpy(saved[1],L[r2],sizeof(int)*N);
            int ml=(rand()%8==0)?2:minlen;
            if(!cyclemove(r1,r2,ml,(rand()%4==0)?minlen+1:N))continue;
            int nc=countAll();int d=nc-cnt;
            if(d>=0||(rand()/(double)RAND_MAX)<exp(d/T)){cnt=nc;
                if(nc>best){best=nc;memcpy(bestL,L,sizeof L);printf("it %ld best %d\n",it,best);fflush(stdout);
                    FILE*f=fopen(out,"w");printL(f,L);fclose(f);}
            } else {memcpy(L[r1],saved[0],sizeof(int)*N);memcpy(L[r2],saved[1],sizeof(int)*N);}
        } else {
            int c1=rand()%N,c2=rand()%N; if(c1==c2)continue;
            for(int r=0;r<N;r++){saved[0][r]=L[r][c1];saved[1][r]=L[r][c2];}
            int ml=(rand()%8==0)?2:minlen;
            if(!colcyclemove(c1,c2,ml,(rand()%4==0)?minlen+1:N))continue;
            int nc=countAll();int d=nc-cnt;
            if(d>=0||(rand()/(double)RAND_MAX)<exp(d/T)){cnt=nc;
                if(nc>best){best=nc;memcpy(bestL,L,sizeof L);printf("it %ld best %d\n",it,best);fflush(stdout);
                    FILE*f=fopen(out,"w");printL(f,L);fclose(f);}
            } else {for(int r=0;r<N;r++){L[r][c1]=saved[0][r];L[r][c2]=saved[1][r];}}
        }
        T*=lam; if(T<0.1)T=0.1;
    }
    printf("final best %d\n",best);
    memcpy(L,bestL,sizeof L);
    FILE*f=fopen(out,"w");printL(f,L);fclose(f);
    return 0;
}

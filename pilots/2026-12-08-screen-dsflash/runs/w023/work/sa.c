#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 20
static int L[N][N];
static int pos[N*N];
static int cnt;

static int countAll(void){
    int tot=0;
    static int used[N];
    for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
        int *a=L[r1],*b=L[r2];
        for(int c=0;c<N;c++){used[c]=a[c]*N+b[c];pos[used[c]]=c+1;}
        for(int c=0;c<N;c++){int p=pos[b[c]*N+a[c]];if(p&&p-1>c)tot++;}
        for(int c=0;c<N;c++)pos[used[c]]=0;
    }
    return tot;
}
static void printL(FILE*f){
    for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");}
}

/* cycle swap between two rows on a cycle of tau */
static int cyclemove(int r1,int r2,int minlen,int maxlen){
    int tau[N]; static int vis[N];
    int *a=L[r1],*b=L[r2];
    /* pos of symbol in row r2 */
    static int posb[N];
    for(int c=0;c<N;c++)posb[b[c]]=c;
    for(int c=0;c<N;c++)tau[c]=posb[a[c]];
    /* find cycles */
    int cyc[N][N],len[N],nc=0;
    memset(vis,0,sizeof vis);
    for(int s=0;s<N;s++) if(!vis[s]){
        int c=s,k=0; int tmp[N];
        while(!vis[c]){vis[c]=1;tmp[k++]=c;c=tau[c];}
        if(k>=minlen&&k<=maxlen){memcpy(cyc[nc],tmp,sizeof(int)*k);len[nc]=k;nc++;}
    }
    if(!nc)return 0;
    int which=rand()%nc;
    for(int i=0;i<len[which];i++){int c=cyc[which][i];int t=a[c];a[c]=b[c];b[c]=t;}
    return 1;
}
static int colcyclemove(int c1,int c2,int minlen,int maxlen){
    int tau[N]; static int vis[N]; static int posb[N];
    for(int r=0;r<N;r++)posb[L[r][c2]]=r;
    for(int r=0;r<N;r++)tau[r]=posb[L[r][c1]];
    int cyc[N][N],len[N],nc=0;
    memset(vis,0,sizeof vis);
    for(int s=0;s<N;s++) if(!vis[s]){
        int r=s,k=0;int tmp[N];
        while(!vis[r]){vis[r]=1;tmp[k++]=r;r=tau[r];}
        if(k>=minlen&&k<=maxlen){memcpy(cyc[nc],tmp,sizeof(int)*k);len[nc]=k;nc++;}
    }
    if(!nc)return 0;
    int which=rand()%nc;
    for(int i=0;i<len[which];i++){int r=cyc[which][i];int t=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t;}
    return 1;
}

int main(int argc,char**argv){
    int mode=atoi(argv[1]); /* 1 = D10 start */
    unsigned seed=atoi(argv[2]);
    long iters=atol(argv[3]);
    srand(seed);
    /* build D10 */
    {
        int idx[10][2];
        for(int i=0;i<10;i++){idx[i][0]=i;}
        /* elements: 0..9 = r^i ; 10..19 = s r^i */
        for(int i=0;i<10;i++){idx[i][1]=i;idx[i][0]=i;}
        for(int x=0;x<N;x++)for(int y=0;y<N;y++){
            int xe=x/10, xi=x%10; /* xe=0 rot i=xi ; xe=1 refl i=xi */
            int ye=y/10, yi=y%10;
            int re,ri;
            if(xe==0&&ye==0){re=0;ri=(xi+yi)%10;}
            else if(xe==0&&ye==1){re=1;ri=(xi+yi)%10;}
            else if(xe==1&&ye==0){re=1;ri=(xi-yi+10)%10;}
            else {re=0;ri=(xi-yi+10)%10;}
            L[x][y]=re*10+ri;
        }
    }
    cnt=countAll();
    int best=cnt; int bestL[N][N]; memcpy(bestL,L,sizeof L);
    printf("start %d\n",cnt);
    double T=atof(argv[4]);
    double lam=atof(argv[5]);
    for(long it=0;it<iters;it++){
        int saved[N][N]; 
        int type=rand()%2;
        int savedRows[2],savedCols[2];
        /* snapshot only touched rows/cols */
        if(type==0){
            int r1=rand()%N,r2=rand()%N; if(r1==r2)continue;
            memcpy(saved[0],L[r1],sizeof(int)*N); memcpy(saved[1],L[r2],sizeof(int)*N);
            int ml = (rand()%10==0)?2:3;
            if(!cyclemove(r1,r2,ml,N)) {continue;}
            int nc=countAll();
            int d=nc-cnt;
            if(d>=0|| (rand()/(double)RAND_MAX) < exp(d/T)){cnt=nc;
                if(nc>best){best=nc;memcpy(bestL,L,sizeof L);printf("it %ld best %d\n",it,best);
                   FILE*f=fopen("best.txt","w");printL(f);fclose(f);}
            } else {memcpy(L[r1],saved[0],sizeof(int)*N);memcpy(L[r2],saved[1],sizeof(int)*N);}
        } else {
            int c1=rand()%N,c2=rand()%N; if(c1==c2)continue;
            for(int r=0;r<N;r++){saved[0][r]=L[r][c1];saved[1][r]=L[r][c2];}
            int ml=(rand()%10==0)?2:3;
            if(!colcyclemove(c1,c2,ml,N))continue;
            int nc=countAll(); int d=nc-cnt;
            if(d>=0||(rand()/(double)RAND_MAX)<exp(d/T)){cnt=nc;
                if(nc>best){best=nc;memcpy(bestL,L,sizeof L);printf("it %ld best %d\n",it,best);
                   FILE*f=fopen("best.txt","w");printL(f);fclose(f);}
            } else {for(int r=0;r<N;r++){L[r][c1]=saved[0][r];L[r][c2]=saved[1][r];}}
        }
        T*=lam;
        if(T<0.05)T=0.05;
    }
    printf("final best %d\n",best);
    FILE*f=fopen("best.txt","w");memcpy(L,bestL,sizeof L);printL(f);fclose(f);
    return 0;
}

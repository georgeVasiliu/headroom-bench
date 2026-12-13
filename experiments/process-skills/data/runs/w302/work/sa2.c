#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#ifndef NN
#define NN 20
#endif
#define N NN

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int n){ return (int)(rnd()%(unsigned long long)n); }
static inline double rndd(){ return (double)(rnd()>>11) * (1.0/9007199254740992.0); }

static signed char L[N][N];
static signed char inv[N][N];   /* inv[r][s] = column of symbol s in row r */
static int cnt[N][N];
static long long total;
static signed char bestL[N][N];
static long long bestTotal=-1;

static inline int paircount(int a,int b){
    const signed char *ra=L[a], *ib=inv[b];
    int k=0;
    for(int c=0;c<N;c++){ int p=ib[ra[c]]; if(c<p && ib[ra[p]]==c) k++; }
    return k;
}
static void setrow(int r){
    for(int c=0;c<N;c++) inv[r][L[r][c]]=c;
}
static void full_recount(void){
    total=0;
    for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){int v=paircount(a,b);cnt[a][b]=v;total+=v;}
}
static void save_best(void){
    char fn[64]; sprintf(fn,"best_%d.txt",N);
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){if(j)fputc(' ',f);fprintf(f,"%d",L[i][j]);}fputc('\n',f);}
    fclose(f);
}
static void note(long long t){
    if(t>bestTotal){bestTotal=t;memcpy(bestL,L,sizeof(L));save_best();
        fprintf(stderr,"best %lld\n",t);fflush(stderr);}
}
int main(int argc,char**argv){
    long long iters = argc>1?atoll(argv[1]):1000000;
    double T0 = argc>2?atof(argv[2]):2.0;
    double Tend = argc>3?atof(argv[3]):0.1;
    int mode = argc>4?atoi(argv[4]):1;
    unsigned long long seed = argc>5?strtoull(argv[5],0,10):12345;
    int ncycles = argc>6?atoi(argv[6]):3;
    rs ^= seed*2654435761ULL+1234567ULL;
    if(mode==0){for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;}
    else if(mode==1){int m=N/2;for(int a=0;a<N;a++)for(int b=0;b<N;b++){
        int e=a/m,k=a%m,e2=b/m,k2=b%m;int ee=(e+e2)%2;int kk=((k+(e==0?k2:-k2))%m+m)%m;L[a][b]=ee*m+kk;}}
    else if(mode==2){for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;}
    else if(mode==3){ /* random quasigroup by random row permutations of cyclic then random trades */
        for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;}
    for(int r=0;r<N;r++)setrow(r);
    full_recount();
    if(mode>=2){
        for(int t=0;t<300*N;t++){
            int r1=ri(N),r2=ri(N); if(r1==r2) continue;
            int perm[N],vis[N];
            for(int c=0;c<N;c++) perm[c]=inv[r2][L[r1][c]];
            int cs[N],cl[N],nc2=0;
            memset(vis,0,sizeof(vis));
            for(int c=0;c<N;c++) if(!vis[c]){int u=c,len=0;while(!vis[u]){vis[u]=1;u=perm[u];len++;}cs[nc2]=c;cl[nc2]=len;nc2++;}
            for(int q=0;q<nc2;q++) if(rndd()<0.5){int u=cs[q];for(int s=0;s<cl[q];s++){signed char t2=L[r1][u];L[r1][u]=L[r2][u];L[r2][u]=t2;u=perm[u];}}
            setrow(r1);setrow(r2);
        }
        for(int r=0;r<N;r++)setrow(r);
        full_recount();
    }
    note(total);
    int others[N];
    long long per = iters/ncycles; if(per<1)per=1;
    double T=T0;
    for(long long it=0; it<iters; it++){
        long long ph = it/per;
        double frac = (double)(it-per*ph)/(double)per;
        T = T0*pow(Tend/T0, frac);
        if(rndd()<0.8){
            int r1=ri(N),r2=ri(N); if(r1==r2){it--;continue;}
            int perm[N],vis[N];
            for(int c=0;c<N;c++) perm[c]=inv[r2][L[r1][c]];
            int cs[N],cl[N],nc2=0;
            memset(vis,0,sizeof(vis));
            for(int c=0;c<N;c++) if(!vis[c]){int u=c,len=0;while(!vis[u]){vis[u]=1;u=perm[u];len++;}cs[nc2]=c;cl[nc2]=len;nc2++;}
            int cols[N],nc=0;
            if(rndd()<0.55){int pk=ri(nc2);int u=cs[pk];for(int s=0;s<cl[pk];s++){cols[nc++]=u;u=perm[u];}}
            else{for(int q=0;q<nc2;q++)if(rndd()<0.5){int u=cs[q];for(int s=0;s<cl[q];s++){cols[nc++]=u;u=perm[u];}}
                 if(nc==0){int u=cs[0];for(int s=0;s<cl[0];s++){cols[nc++]=u;u=perm[u];}}}
            int no=0;for(int x=0;x<N;x++)if(x!=r1&&x!=r2)others[no++]=x;
            long long oldsum=0;
            for(int q=0;q<no;q++){int x=others[q];
                oldsum+=cnt[r1<x?r1:x][r1<x?x:r1]; oldsum+=cnt[r2<x?r2:x][r2<x?x:r2];}
            oldsum+=cnt[r1<r2?r1:r2][r1<r2?r2:r1];
            for(int q=0;q<nc;q++){int c=cols[q];signed char t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
            setrow(r1);setrow(r2);
            long long newsum=0;
            for(int q=0;q<no;q++){int x=others[q];
                int v1=paircount(r1,x);cnt[r1<x?r1:x][r1<x?x:r1]=v1;newsum+=v1;
                int v2=paircount(r2,x);cnt[r2<x?r2:x][r2<x?x:r2]=v2;newsum+=v2;}
            int v3=paircount(r1,r2);cnt[r1<r2?r1:r2][r1<r2?r2:r1]=v3;newsum+=v3;
            long long nt=total-oldsum+newsum;
            long long delta=nt-total;
            if(delta>=0 || rndd()<exp((double)delta/T)){total=nt;note(total);}
            else{
                for(int q=0;q<nc;q++){int c=cols[q];signed char t2=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t2;}
                setrow(r1);setrow(r2);
                for(int q=0;q<no;q++){int x=others[q];
                    int a=r1<x?r1:x,b=r1<x?x:r1;cnt[a][b]=paircount(a,b);
                    a=r2<x?r2:x;b=r2<x?x:r2;cnt[a][b]=paircount(a,b);}
                int a=r1<r2?r1:r2,b=r1<r2?r2:r1;cnt[a][b]=paircount(a,b);
            }
        } else {
            int c1=ri(N),c2=ri(N); if(c1==c2){it--;continue;}
            int perm[N],vis[N];
            int colinv[N];
            for(int r=0;r<N;r++) colinv[L[r][c2]]=r;
            for(int r=0;r<N;r++) perm[r]=colinv[L[r][c1]];
            int cs[N],cl[N],nc2=0;
            memset(vis,0,sizeof(vis));
            for(int r=0;r<N;r++) if(!vis[r]){int u=r,len=0;while(!vis[u]){vis[u]=1;u=perm[u];len++;}cs[nc2]=r;cl[nc2]=len;nc2++;}
            int rows[N],nr=0;
            if(rndd()<0.55){int pk=ri(nc2);int u=cs[pk];for(int s=0;s<cl[pk];s++){rows[nr++]=u;u=perm[u];}}
            else{for(int q=0;q<nc2;q++)if(rndd()<0.5){int u=cs[q];for(int s=0;s<cl[q];s++){rows[nr++]=u;u=perm[u];}}
                 if(nr==0){int u=cs[0];for(int s=0;s<cl[0];s++){rows[nr++]=u;u=perm[u];}}}
            for(int q=0;q<nr;q++){int r=rows[q];signed char t2=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t2;}
            for(int q=0;q<nr;q++) setrow(rows[q]);
            long long old=total;
            full_recount();
            long long delta=total-old;
            if(delta>=0 || rndd()<exp((double)delta/T)){note(total);}
            else{
                for(int q=0;q<nr;q++){int r=rows[q];signed char t2=L[r][c1];L[r][c1]=L[r][c2];L[r][c2]=t2;}
                for(int q=0;q<nr;q++) setrow(rows[q]);
                full_recount();
            }
        }
    }
    printf("mode %d T0 %g cycles %d best %lld\n",mode,T0,ncycles,bestTotal);
    FILE*f=fopen("out.txt","w");
    for(int i=0;i<N;i++){for(int j=0;j<N;j++){if(j)fputc(' ',f);fprintf(f,"%d",bestL[i][j]);}fputc('\n',f);}
    fclose(f);
    return 0;
}

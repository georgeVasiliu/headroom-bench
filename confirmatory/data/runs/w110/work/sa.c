#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
static int N;
static int L[MAXN][MAXN];
static int pos[MAXN][MAXN];   /* pos[row][sym]=col */
static int posc[MAXN][MAXN];  /* posc[col][sym]=row */
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int ri(int m){ return (int)(xr()%(unsigned long long)m); }

static inline int contrib(int a,int b){
    int cnt=0;
    const int *La=L[a]; const int *pb=pos[b];
    for(int c=0;c<N;c++){
        int c2=pb[La[c]];
        if(c2>c && pb[La[c2]]==c) cnt++;
    }
    return cnt;
}
static int totalic(void){
    int s=0;
    for(int a=0;a<N;a++) for(int b=a+1;b<N;b++) s+=contrib(a,b);
    return s;
}
static void rebuild(void){
    for(int r=0;r<N;r++) for(int s=0;s<N;s++){ pos[r][s]=-1; }
    for(int c=0;c<N;c++) for(int s=0;s<N;s++){ posc[c][s]=-1; }
    for(int r=0;r<N;r++) for(int c=0;c<N;c++){ int s=L[r][c]; pos[r][s]=c; posc[c][s]=r; }
}
static void save(const char*fn){
    FILE*f=fopen(fn,"w");
    for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ fprintf(f,"%d%c",L[r][c], c==N-1?'\n':' '); } }
    fclose(f);
}
static int load(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return -1;
    for(int r=0;r<N;r++) for(int c=0;c<N;c++){ if(fscanf(f,"%d",&L[r][c])!=1){fclose(f);return -1;} }
    fclose(f); return 0;
}
static int cmpint(const void*x,const void*y){ return (*(const int*)x)-(*(const int*)y); }
static int checkvalid(void){
    int t[MAXN];
    for(int r=0;r<N;r++){ for(int c=0;c<N;c++) t[c]=L[r][c]; qsort(t,N,sizeof(int),cmpint);
        for(int c=1;c<N;c++) if(t[c]==t[c-1]) return 0; }
    for(int c=0;c<N;c++){ for(int r=0;r<N;r++) t[r]=L[r][c]; qsort(t,N,sizeof(int),cmpint);
        for(int r=1;r<N;r++) if(t[r]==t[r-1]) return 0; }
    return 1;
}

int main(int argc,char**argv){
    if(argc<6){ fprintf(stderr,"usage: sa N secs seed infile|- outfile [tstart tend]\n"); return 1; }
    N=atoi(argv[1]);
    double secs=atof(argv[2]);
    rs = strtoull(argv[3],0,10)*6364136223846793005ULL + 88172645463325252ULL;
    if(rs==0) rs=12345;
    const char*inf=argv[4]; const char*outf=argv[5];
    double Tstart = (argc>6)? atof(argv[6]) : 4.0;
    double Tend   = (argc>7)? atof(argv[7]) : 0.06;
    if(strcmp(inf,"-")==0){
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
        /* random row/col/sym permutations */
        int p[MAXN];
        for(int i=0;i<N;i++) p[i]=i;
        for(int i=N-1;i>0;i--){ int j=ri(i+1); int t=p[i];p[i]=p[j];p[j]=t; }
        int tmp[MAXN][MAXN];
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) tmp[i][j]=L[p[i]][j];
        memcpy(L,tmp,sizeof(tmp));
        for(int i=0;i<N;i++) p[i]=i;
        for(int i=N-1;i>0;i--){ int j=ri(i+1); int t=p[i];p[i]=p[j];p[j]=t; }
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) tmp[i][j]=L[i][p[j]];
        memcpy(L,tmp,sizeof(tmp));
        for(int i=0;i<N;i++) p[i]=i;
        for(int i=N-1;i>0;i--){ int j=ri(i+1); int t=p[i];p[i]=p[j];p[j]=t; }
        for(int i=0;i<N;i++) for(int j=0;j<N;j++) tmp[i][j]=p[L[i][j]];
        memcpy(L,tmp,sizeof(tmp));
    } else {
        if(load(inf)!=0){ fprintf(stderr,"cannot load %s\n",inf); return 1; }
    }
    if(!checkvalid()){ fprintf(stderr,"input not latin\n"); return 1; }
    rebuild();
    int cur=totalic();
    int best=cur;
    save(outf);
    fprintf(stderr,"start ic=%d\n",cur);
    int bestL[MAXN][MAXN];
    memcpy(bestL,L,sizeof(L));
    double tbegin=(double)clock();
    double total=secs*CLOCKS_PER_SEC;
    int round=0;
    long long iters=0;
    int cyc[MAXN], ncyc;
    while((double)clock()-tbegin < total){
        /* one annealing round */
        double remain = total - ((double)clock()-tbegin);
        double dur = remain; if(dur > total*0.30) dur = total*0.30;
        double tr0=(double)clock();
        double T=Tstart;
        for(;;){
            for(int k=0;k<256;k++){
                iters++;
                int a=ri(N), b=ri(N); while(b==a) b=ri(N);
                int isrow = (int)(xr()&1);
                /* build permutation & cycles */
                int perm[MAXN], vis[MAXN];
                if(isrow){
                    for(int c=0;c<N;c++) perm[c]=pos[b][L[a][c]];
                } else {
                    for(int r=0;r<N;r++) perm[r]=posc[b][L[r][a]];
                }
                for(int i=0;i<N;i++) vis[i]=0;
                /* pick a random cycle */
                int ncy=0; int startpick = ri(N);
                int s0=-1;
                /* collect cycles; choose one at random */
                int chosen[MAXN], nch=0;
                {
                    /* find the cycle containing a random unvisited start, retry to get random cycle */
                    int tries=0; int st=-1;
                    while(tries<N){ st = ri(N); if(!vis[st]) break; tries++; }
                    /* simple: walk all cycles, store each, pick one uniformly */
                    int nc=0; int cycstarts[MAXN];
                    for(int i=0;i<N;i++){
                        if(!vis[i]){ cycstarts[nc++]=i; int x=i; while(!vis[x]){ vis[x]=1; x=perm[x]; } }
                    }
                    (void)st;
                    int pick=ri(nc);
                    int x=cycstarts[pick]; nch=0;
                    do { chosen[nch++]=x; x=perm[x]; } while(x!=cycstarts[pick]);
                }
                (void)startpick;(void)s0;(void)ncyc;(void)cyc;
                /* old contributions of affected pairs */
                int oldsum=0, newsum=0;
                if(isrow){
                    oldsum += contrib(a,b);
                    for(int x=0;x<N;x++) if(x!=a&&x!=b){ oldsum += contrib(a<x?a:x, a<x?x:a); oldsum += contrib(b<x?b:x, b<x?x:b); }
                    for(int i=0;i<nch;i++){ int c=chosen[i]; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
                    /* rebuild pos/posc for rows a,b */
                    for(int s=0;s<N;s++){ pos[a][s]=-1; pos[b][s]=-1; }
                    for(int c=0;c<N;c++){ pos[a][L[a][c]]=c; pos[b][L[b][c]]=c; }
                    for(int i=0;i<nch;i++){ int c=chosen[i]; posc[c][L[a][c]]=a; posc[c][L[b][c]]=b; }
                    newsum += contrib(a,b);
                    for(int x=0;x<N;x++) if(x!=a&&x!=b){ newsum += contrib(a<x?a:x, a<x?x:a); newsum += contrib(b<x?b:x, b<x?x:b); }
                } else {
                    for(int r1=0;r1<N;r1++) for(int r2=r1+1;r2<N;r2++) oldsum+=contrib(r1,r2);
                    for(int i=0;i<nch;i++){ int r=chosen[i]; int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
                    for(int s=0;s<N;s++){ posc[a][s]=-1; posc[b][s]=-1; }
                    for(int r=0;r<N;r++){ posc[a][L[r][a]]=r; posc[b][L[r][b]]=r; }
                    for(int i=0;i<nch;i++){ int r=chosen[i]; pos[r][L[r][a]]=a; pos[r][L[r][b]]=b; }
                    for(int r1=0;r1<N;r1++) for(int r2=r1+1;r2<N;r2++) newsum+=contrib(r1,r2);
                }
                int delta = newsum-oldsum;
                int accept;
                if(delta>=0) accept=1;
                else accept = ( (double)(xr()%1000000)/1000000.0 < exp((double)delta/T) );
                if(accept){
                    cur += delta;
                    if(cur>best){ best=cur; save(outf); memcpy(bestL,L,sizeof(L)); }
                } else {
                    /* undo */
                    if(isrow){
                        for(int i=0;i<nch;i++){ int c=chosen[i]; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
                        for(int s=0;s<N;s++){ pos[a][s]=-1; pos[b][s]=-1; }
                        for(int c=0;c<N;c++){ pos[a][L[a][c]]=c; pos[b][L[b][c]]=c; }
                        for(int i=0;i<nch;i++){ int c=chosen[i]; posc[c][L[a][c]]=a; posc[c][L[b][c]]=b; }
                    } else {
                        for(int i=0;i<nch;i++){ int r=chosen[i]; int t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; }
                        for(int s=0;s<N;s++){ posc[a][s]=-1; posc[b][s]=-1; }
                        for(int r=0;r<N;r++){ posc[a][L[r][a]]=r; posc[b][L[r][b]]=r; }
                        for(int i=0;i<nch;i++){ int r=chosen[i]; pos[r][L[r][a]]=a; pos[r][L[r][b]]=b; }
                    }
                }
            }
            double el=(double)clock()-tr0;
            if(el>=dur) break;
            double p=el/dur;
            T = Tstart*pow(Tend/Tstart,p);
        }
        /* restore best for next round */
        if(cur<best){ memcpy(L,bestL,sizeof(L)); rebuild(); cur=best; }
        round++;
        fprintf(stderr,"round %d best=%d cur=%d iters=%lld\n",round,best,cur,iters);
    }
    memcpy(L,bestL,sizeof(L)); rebuild();
    save(outf);
    printf("BEST %d\n",totalic());
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef NN
#define N 20
#else
#define N NN
#endif

static int L[N][N];
static int contrib[N][N]; /* for i<j: #2-cycles between rows i,j */
static long total;
static unsigned long long rs;
static double temp;

static inline unsigned long long rnd64(void){
    rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;
}
static inline int rnd(int m){ return (int)(rnd64() % (unsigned)m); }
static inline double rndd(void){ return (double)(rnd64()>>11) * (1.0/9007199254740992.0); }

static inline int pair_count(int a,int b){
    int sg[N];
    for(int c=0;c<N;c++) sg[L[a][c]] = L[b][c];
    int cnt=0;
    for(int x=0;x<N;x++){ int y=sg[x]; if(y!=x && sg[y]==x) cnt++; }
    return cnt/2;
}

static long full_count(void){
    long s=0;
    for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ int v=pair_count(i,j); contrib[i][j]=v; s+=v; }
    return s;
}

/* group table helpers */
static int gm[20][20];
static void build_group(int kind){
    /* kind 0: cyclic Z20 ; 1: dihedral ; 2: Z2^2 x Z5 ; 3: dicyclic ; 4: Z2 x Z10 */
    for(int a=0;a<20;a++)for(int b=0;b<20;b++){
        int v=0;
        if(kind==0){ v=(a+b)%20; }
        else if(kind==1){
            int A=a%10, ea=a/10, B=b%10, eb=b/10;
            /* element a = r^A s^{ea} ; product (r^A s^{ea})(r^B s^{eb}) = r^{A + (ea? -B : B)} s^{ea+eb mod2} */
            int k = A + (ea? (10-B)%10 : B);
            k%=10;
            int e=(ea+eb)%2;
            v = k + 10*e;
        }
        else if(kind==2){
            /* a=(x, y) x in 0..3 (Z2^2), y in 0..4 (Z5) : a = y*4+x */
            int xa=a%4, ya=a/4, xb=b%4, yb=b/4;
            int x=xa^xb; int y=(ya+yb)%5;
            v=y*4+x;
        }
        else if(kind==3){
            /* Z2 x Z10 : a = (x,y) x in 0..1, y in 0..9 : a = y*2+x */
            int xa=a%2, ya=a/2, xb=b%2, yb=b/2;
            int x=xa^xb; int y=(ya+yb)%10;
            v=y*2+x;
        }
        else if(kind==4){
            /* Z5 semidirect Z4 with action x-> -x  (dicyclic-like) : a=(y,x) y in 0..4, x in 0..3 */
            int ya=a%5, xa=a/5, yb=b%5, xb=b/5;
            int x=(xa+xb)%4;
            int sgn = (xa%2)? -1: 1;
            int y=((ya + sgn*yb)%5+5)%5;
            v=y + 5*x;
        }
        gm[a][b]=v;
    }
}

static void print_sq(void){
    for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ printf("%d",L[i][j]); if(j<N-1) printf(" "); } printf("\n"); }
}

static void save(const char *fn){
    FILE*f=fopen(fn,"w");
    for(int i=0;i<N;i++){ for(int j=0;j<N;j++){ fprintf(f,"%d",L[i][j]); if(j<N-1) fprintf(f," "); } fprintf(f,"\n"); }
    fclose(f);
}

static void transpose_state(void){
    int T[N][N];
    for(int i=0;i<N;i++)for(int j=0;j<N;j++) T[i][j]=L[j][i];
    memcpy(L,T,sizeof(T));
    total=full_count();
}

int main(int argc,char**argv){
    int init = argc>1? atoi(argv[1]) : 0;
    rs = argc>2? strtoull(argv[2],0,10) : 12345;
    long iters = argc>3? atol(argv[3]) : 2000000;
    const char*out = argc>4? argv[4] : "best.txt";
    double T0 = argc>5? atof(argv[5]) : 1.5;
    double T1 = argc>6? atof(argv[6]) : 0.03;
    if(rs==0) rs=88172645463325252ULL;

    if(init<=4){
        build_group(init);
        for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=gm[i][j];
    } else {
        /* random walk from cyclic */
        for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%N;
        long W = 20000;
        for(long it=0;it<W;it++){
            int a=rnd(N), b=rnd(N); if(a==b) continue;
            int sg[N];
            for(int c=0;c<N;c++) sg[L[a][c]]=L[b][c];
            /* random subset: each cycle independently with prob 1/2 */
            int vis[N]; memset(vis,0,sizeof(vis));
            int sel[N]; memset(sel,0,sizeof(sel));
            for(int x=0;x<N;x++) if(!vis[x]){
                int cyc[N], len=0, y=x;
                while(!vis[y]){ vis[y]=1; cyc[len++]=y; y=sg[y]; }
                if(len>=3 && (rnd64()&1)) for(int k=0;k<len;k++) sel[cyc[k]]=1;
            }
            for(int c=0;c<N;c++) if(sel[L[a][c]]){ int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
        }
        /* also some column random moves */
        for(long it=0;it<W/4;it++){
            int c1=rnd(N), c2=rnd(N); if(c1==c2) continue;
            int sg[N];
            for(int r=0;r<N;r++) sg[L[r][c1]]=L[r][c2];
            int vis[N]; memset(vis,0,sizeof(vis));
            int sel[N]; memset(sel,0,sizeof(sel));
            for(int x=0;x<N;x++) if(!vis[x]){
                int cyc[N], len=0, y=x;
                while(!vis[y]){ vis[y]=1; cyc[len++]=y; y=sg[y]; }
                if(len>=3 && (rnd64()&1)) for(int k=0;k<len;k++) sel[cyc[k]]=1;
            }
            for(int r=0;r<N;r++) if(sel[L[r][c1]]){ int t=L[r][c1]; L[r][c1]=L[r][c2]; L[r][c2]=t; }
        }
    }
    total = full_count();
    long best = total;
    save(out);
    fprintf(stderr,"init %d score %ld\n",init,total);

    /* SA */
    double logT0=log(T0), logT1=log(T1);
    for(long it=0; it<iters; it++){
        temp = exp(logT0 + (logT1-logT0)*(double)it/(double)iters);
        int colmove = (rnd(1000)==0);
        if(colmove) transpose_state();
        int a=rnd(N), b=rnd(N);
        if(a==b){ if(colmove) transpose_state(); continue; }
        int sg[N];
        for(int c=0;c<N;c++) sg[L[a][c]]=L[b][c];
        int vis[N]; memset(vis,0,sizeof(vis));
        int sel[N]; memset(sel,0,sizeof(sel));
        int any=0;
        for(int x=0;x<N;x++) if(!vis[x]){
            int cyc[N], len=0, y=x;
            while(!vis[y]){ vis[y]=1; cyc[len++]=y; y=sg[y]; }
            if(len>=3 && (rnd64()&1)){ for(int k=0;k<len;k++) sel[cyc[k]]=1; any=1; }
        }
        if(!any){ if(colmove) transpose_state(); continue; }
        long oldsum=0;
        for(int r=0;r<N;r++){
            if(r==a||r==b) continue;
            int lo=a<r?a:r, hi=a<r?r:a; oldsum+=contrib[lo][hi];
            lo=b<r?b:r; hi=b<r?r:b; oldsum+=contrib[lo][hi];
        }
        { int lo=a<b?a:b, hi=a<b?b:a; oldsum+=contrib[lo][hi]; }
        for(int c=0;c<N;c++) if(sel[L[a][c]]){ int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
        long newsum=0;
        for(int r=0;r<N;r++){
            if(r==a||r==b) continue;
            int lo=a<r?a:r, hi=a<r?r:a; int v=pair_count(lo,hi); contrib[lo][hi]=v; newsum+=v;
            lo=b<r?b:r; hi=b<r?r:b; v=pair_count(lo,hi); contrib[lo][hi]=v; newsum+=v;
        }
        { int lo=a<b?a:b, hi=a<b?b:a; int v=pair_count(lo,hi); contrib[lo][hi]=v; newsum+=v; }
        long d = newsum-oldsum;
        int accept = (d>=0) || (rndd() < exp((double)d/temp));
        if(accept){
            total += d;
            if(total>best){ best=total; save(out); fprintf(stderr,"it %ld best %ld\n",it,best); }
        } else {
            for(int c=0;c<N;c++) if(sel[L[b][c]]){ int t=L[b][c]; L[b][c]=L[a][c]; L[a][c]=t; }
            /* restore contrib for pairs involving a,b */
            for(int r=0;r<N;r++){
                if(r==a||r==b) continue;
                int lo=a<r?a:r, hi=a<r?r:a; contrib[lo][hi]=pair_count(lo,hi);
                lo=b<r?b:r; hi=b<r?r:b; contrib[lo][hi]=pair_count(lo,hi);
            }
            { int lo=a<b?a:b, hi=a<b?b:a; contrib[lo][hi]=pair_count(lo,hi); }
        }
        if(colmove) transpose_state();
    }
    fprintf(stderr,"final best %ld\n",best);
    return 0;
}

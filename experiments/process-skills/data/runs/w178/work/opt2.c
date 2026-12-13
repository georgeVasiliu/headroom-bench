#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int C[N+1][N+1];
static int x[N+1];
static long long g[N+1];
static long long dl[N+1];
static long long E;
static int bestx[N+1];
static long long bestE;

static unsigned long long rngstate;
static inline unsigned long long rnd(void){
    rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
    return rngstate;
}
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void buildC(void){
    memset(C,0,sizeof(C));
    for(int d=1; d<=N; d++){
        int n = N/d;
        for(int a=1;a<=n;a++)
            for(int b=1;b<=n;b++){
                int m = a>b?a:b;
                C[a*d][b*d] += (n - m + 1);
            }
    }
}

static void recompute(void){
    for(int i=1;i<=N;i++){
        long long s=0;
        const int *Ci = C[i];
        for(int j=1;j<=N;j++) s += (long long)Ci[j]*x[j];
        g[i]=s;
    }
    long long e=0;
    for(int i=1;i<=N;i++) e += (long long)x[i]*g[i];
    E=e;
    for(int i=1;i<=N;i++) dl[i] = -4LL*x[i]*(g[i] - (long long)C[i][i]*x[i]);
}

static inline void flip(int i){
    E += dl[i];
    long long xi = x[i];
    const int *Ci = C[i];
    for(int j=1;j<=N;j++) g[j] -= 2*xi*(long long)Ci[j];
    x[i] = -x[i];
    for(int j=1;j<=N;j++) dl[j] = -4LL*x[j]*(g[j] - (long long)C[j][j]*x[j]);
}

static void checkbest(void){
    if(E < bestE){ bestE = E; memcpy(bestx,x,sizeof(x)); }
}

static void descend(void){
    int plateau = 0;
    for(;;){
        int bi=-1; long long bd=0;
        for(int i=1;i<=N;i++) if(dl[i]<bd){ bd=dl[i]; bi=i; }
        if(bi>=0){ flip(bi); plateau=0; continue; }
        if(plateau<40){
            // random zero-delta move
            int cand[64],nc=0;
            for(int i=1;i<=N && nc<64;i++) if(dl[i]==0) cand[nc++]=i;
            if(nc==0) break;
            flip(cand[rnd()%nc]); plateau++;
            continue;
        }
        break;
    }
    checkbest();
}

/* exhaustive optimization over a window of W indices, using Gray code */
static int win[N];
static int ysign[N+1];
static long long Qw[26][26];
static long long hw[26];
static long long Gy[26];

static void optimize_window(int W){
    int inw[N+1];
    memset(inw,0,sizeof(inw));
    for(int a=0;a<W;a++) inw[win[a]]=1;
    for(int a=0;a<W;a++){
        int i=win[a];
        long long h=0;
        const int *Ci=C[i];
        for(int j=1;j<=N;j++) if(!inw[j]) h += (long long)Ci[j]*x[j];
        hw[a]=h;
        for(int b=0;b<W;b++) Qw[a][b]=C[i][win[b]];
    }
    int y[26];
    for(int a=0;a<W;a++) y[a]=x[win[a]];
    for(int a=0;a<W;a++){
        long long s=hw[a];
        for(int b=0;b<W;b++) s += Qw[a][b]*y[b];
        Gy[a]=s;
    }
    long long f=0;
    for(int a=0;a<W;a++) f += (long long)y[a]*Gy[a]; // note: includes hw twice? careful
    /* recompute f properly */
    f=0;
    for(int a=0;a<W;a++){ f += 2*y[a]*hw[a]; for(int b=0;b<W;b++) f += Qw[a][b]*y[a]*y[b]; }
    long long bestf=f; int bestmask=0;
    int mask=0;
    for(long long t=1;t<(1LL<<W);t++){
        int bit = __builtin_ctzll(t);
        int a = bit;
        /* gray code: flip bit a */
        long long d = -4LL*y[a]*Gy[a];
        f += d;
        long long ya=y[a];
        for(int b=0;b<W;b++) Gy[b] -= 2*ya*Qw[a][b];
        y[a]=-y[a];
        mask ^= (1<<a);
        if(f<bestf){ bestf=f; bestmask=mask; }
    }
    /* apply best */
    for(int a=0;a<W;a++){
        int want = (bestmask>>a)&1 ? -x[win[a]] : x[win[a]];
        if(want != x[win[a]]) flip(win[a]);
    }
}

int main(int argc,char**argv){
    unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345ULL;
    double tl = argc>2?atof(argv[2]):30.0;
    const char *out = argc>3?argv[3]:"best.txt";
    const char *initf = argc>4?argv[4]:"";
    int W = argc>5?atoi(argv[5]):16;
    if(W<4) W=4; if(W>24) W=24;
    rngstate = seed*2862933555777941757ULL + 3037000493ULL;
    if(!rngstate) rngstate=88172645463325252ULL;
    for(int k=0;k<20;k++) rnd();

    buildC();

    bestE = (long long)1<<62;
    int have=0;
    if(initf[0]){
        FILE*f=fopen(initf,"r");
        if(f){
            char buf[100000]; int n=0; int ch;
            while((ch=fgetc(f))!=EOF && n<N){ if(ch=='+'){x[++n]=1;} else if(ch=='-'){x[++n]=-1;} }
            fclose(f);
            if(n==N){ recompute(); checkbest(); have=1; }
        }
    }
    if(!have){
        for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
        recompute(); checkbest();
    }

    clock_t t0 = clock();
    long long wins=0, restarts=0;
    int iter=0;
    while(1){
        double elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(elapsed>tl) break;
        iter++;
        /* choose window: mix of consecutive blocks and random subsets */
        int mode = rnd()%10;
        if(mode<7){
            int len = W - (int)(rnd()%3);
            int s = 1 + (int)(rnd()%(unsigned)(N-len+1));
            for(int a=0;a<len;a++) win[a]=s+a;
            optimize_window(len);
        } else {
            /* random subset, biased toward small indices */
            int len = W - (int)(rnd()%3);
            int used[N+1]; memset(used,0,sizeof(used));
            int cnt=0;
            while(cnt<len){
                int i;
                if(rnd()%3==0) i = 1+(int)(rnd()%N);
                else i = 1+(int)(rnd()% (unsigned)(1+(rnd()%N)));
                if(!used[i]){ used[i]=1; win[cnt++]=i; }
            }
            optimize_window(len);
        }
        wins++;
        if(E<bestE) checkbest();
        /* occasionally descend + perturb */
        if((iter&255)==0){
            descend();
            if(E>bestE){
                memcpy(x,bestx,sizeof(x)); recompute();
            }
            int k=1+(int)(rnd()%(unsigned)(1+N/8));
            for(int t=0;t<k;t++) flip(1+(int)(rnd()%N));
        }
        if((rnd()%2000)==0){
            for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
            recompute(); descend(); restarts++;
        }
    }
    checkbest();
    FILE*f=fopen(out,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]==1?'+':'-',f);
    fputc('\n',f);
    fclose(f);
    printf("bestE %lld wins %lld restarts %lld\n",bestE,wins,restarts);
    return 0;
}

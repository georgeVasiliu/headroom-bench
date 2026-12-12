#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int b[N+1][N+1];
static long long a[N+1];
static int x[N+1], bestx[N+1];
static long long g[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static char *OUTF;

static void build(){
    memset(a,0,sizeof a); memset(b,0,sizeof b);
    for(int d=1;d<=N;d++){
        int L=N/d;
        for(int i=1;i<=L;i++) a[i*d] += (long long)(L-i+1);
        for(int i=1;i<=L;i++) for(int j=i+1;j<=L;j++) b[i*d][j*d] += L-j+1;
    }
    for(int p=1;p<=N;p++) for(int q=p+1;q<=N;q++) b[q][p]=b[p][q];
}
static long long energy(int *xx){
    long long E=0;
    for(int p=1;p<=N;p++){ E+=a[p]; for(int q=p+1;q<=N;q++) E += (xx[p]==xx[q]? 2LL:-2LL)*b[p][q]; }
    return E;
}
static void compute_g(){
    for(int p=1;p<=N;p++){ long long s=0; for(int q=1;q<=N;q++) if(q!=p) s+=(long long)b[p][q]*x[q]; g[p]=s; }
}
static void do_flip(int p){ int d=-2*x[p]; x[p]=-x[p]; for(int q=1;q<=N;q++) if(q!=p) g[q]+=(long long)b[p][q]*d; }
static void save(){ FILE*f=fopen(OUTF,"w"); for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f); fputc('\n',f); fclose(f); }
static void trybest(long long E){
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); save(); fprintf(stderr,"  new best %lld\n",bestE); }
}
static long long twoopt(long long E){
    while(1){
        long long bd=0; int bp=0,bq=0;
        for(int p=1;p<=N;p++){
            long long dp=-4LL*x[p]*g[p];
            for(int q=p+1;q<=N;q++){
                long long d=dp-4LL*x[q]*g[q]+8LL*b[p][q]*x[p]*x[q];
                if(d<bd){bd=d;bp=p;bq=q;}
            }
        }
        if(!bp) return E;
        E+=bd; do_flip(bp); do_flip(bq);
    }
}
static long long threeopt(long long E){
    int improved=0;
    long long bd=0; int bp=0,bq=0,br=0;
    for(int p=1;p<=N;p++) for(int q=p+1;q<=N;q++){
        long long dpq=-4LL*x[p]*g[p]-4LL*x[q]*g[q]+8LL*b[p][q]*x[p]*x[q];
        for(int r=q+1;r<=N;r++){
            long long d=dpq-4LL*x[r]*g[r]+8LL*b[p][r]*x[p]*x[r]+8LL*b[q][r]*x[q]*x[r];
            if(d<bd){bd=d;bp=p;bq=q;br=r;}
        }
    }
    if(bp){ E+=bd; do_flip(bp); do_flip(bq); do_flip(br); improved=1; }
    return improved? E : E;
}
static long long kick(int k){
    long long dE=0;
    for(int t=0;t<k;t++){ int p=1+(int)(rnd64()%N); dE+=-4LL*x[p]*g[p]; do_flip(p); }
    return dE;
}
int main(int argc,char**argv){
    unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
    long long iters=argc>2?atoll(argv[2]):1000000;
    int rounds=argc>3?atoi(argv[3]):10;
    int tenbase=argc>4?atoi(argv[4]):12;
    OUTF=argc>5?argv[5]:"/work/c/best.txt";
    char*initf=argc>6?argv[6]:"";
    rs=seed*2654435761u+12345; if(!rs)rs=1;
    build(); bestE=(long long)1<<62;
    int haveinit=strlen(initf)>0;
    for(int r=0;r<rounds;r++){
        if(r==0&&haveinit){
            FILE*f=fopen(initf,"r"); int c,k=0;
            while((c=fgetc(f))!=EOF&&k<N){ if(c=='+'){k++;x[k]=1;} else if(c=='-'){k++;x[k]=-1;} } fclose(f);
            compute_g();
        } else if(r==0){ for(int p=1;p<=N;p++) x[p]=(rnd64()&1)?1:-1; compute_g(); }
        else { memcpy(x,bestx,sizeof(int)*(N+1)); compute_g(); kick(1+(int)(rnd64()%(unsigned long long)(20+r*5))); }
        long long E=energy(x);
        E=twoopt(E);
        trybest(E);
        static int tabu[N+1]; for(int p=1;p<=N;p++) tabu[p]=0;
        long long lastimp=0;
        long long stall=iters/8+1000;
        for(long long it=1; it<=iters; it++){
            long long bd=(long long)1<<62; int bp=0;
            for(int p=1;p<=N;p++){
                long long d=-4LL*x[p]*g[p];
                if(d<bd && (tabu[p]<=it || E+d<bestE)){ bd=d; bp=p; }
            }
            if(!bp){ memset(tabu,0,sizeof tabu); continue; }
            E+=bd; do_flip(bp); tabu[bp]=it+tenbase+(int)(rnd64()%7);
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); save(); lastimp=it; }
            if(it-lastimp>stall){
                memcpy(x,bestx,sizeof(int)*(N+1)); compute_g(); E=bestE;
                E+=kick(1+(int)(rnd64()%60));
                memset(tabu,0,sizeof tabu); lastimp=it;
            }
        }
        E=twoopt(E); trybest(E);
        fprintf(stderr,"round %d E=%lld best=%lld\n",r,E,bestE);
    }
    printf("%lld\n",bestE);
    return 0;
}

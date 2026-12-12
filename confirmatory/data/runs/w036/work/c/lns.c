#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int b[N+1][N+1];
static long long a[N+1];
static int x[N+1], bestx[N+1], rbx[N+1];
static long long g[N+1];
static long long bestE, bestE_overall;
static int obx[N+1];
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static char *OUTF;
static void build(){
    memset(a,0,sizeof a); memset(b,0,sizeof b);
    for(int d=1;d<=N;d++){ int L=N/d;
        for(int i=1;i<=L;i++) a[i*d]+=(long long)(L-i+1);
        for(int i=1;i<=L;i++) for(int j=i+1;j<=L;j++) b[i*d][j*d]+=L-j+1; }
    for(int p=1;p<=N;p++) for(int q=p+1;q<=N;q++) b[q][p]=b[p][q];
}
static long long energy(int *xx){
    long long E=0;
    for(int p=1;p<=N;p++){ E+=a[p]; for(int q=p+1;q<=N;q++) E+=(xx[p]==xx[q]?2LL:-2LL)*b[p][q]; }
    return E;
}
static void compute_g(){ for(int p=1;p<=N;p++){ long long s=0; for(int q=1;q<=N;q++) if(q!=p) s+=(long long)b[p][q]*x[q]; g[p]=s; } }
static void do_flip(int p){ int d=-2*x[p]; x[p]=-x[p]; for(int q=1;q<=N;q++) if(q!=p) g[q]+=(long long)b[p][q]*d; }
static void savef(const char*fn,int*v){ FILE*f=fopen(fn,"w"); for(int p=1;p<=N;p++) fputc(v[p]==1?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
    unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
    long long totalIters=argc>2?atoll(argv[2]):10000000;
    int K=argc>3?atoi(argv[3]):120;
    int inner=argc>4?atoi(argv[4]):4000;
    OUTF=argc>5?argv[5]:"/work/c/L.txt";
    char*initf=argc>6?argv[6]:"";
    int tenbase=argc>7?atoi(argv[7]):10;
    rs=seed*2654435761u+12345; if(!rs)rs=1;
    build();
    if(strlen(initf)>0){ FILE*f=fopen(initf,"r"); int c,k=0;
        while((c=fgetc(f))!=EOF&&k<N){ if(c=='+'){k++;x[k]=1;} else if(c=='-'){k++;x[k]=-1;} } fclose(f); }
    else for(int p=1;p<=N;p++) x[p]=(rnd64()&1)?1:-1;
    compute_g(); long long E=energy(x);
    bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
    bestE_overall=E; memcpy(obx,x,sizeof(int)*(N+1));
    savef(OUTF,obx);
    int *S=malloc(sizeof(int)*(K+1)), *pos=malloc(sizeof(int)*(N+1));
    int *tabu=malloc(sizeof(int)*(K+1));
    static int perm[N+1];
    long long done=0; int round=0;
    while(done<totalIters){
        round++;
        // random subset
        for(int p=1;p<=N;p++) perm[p]=p;
        for(int i=1;i<=K;i++){ int j=i+(int)(rnd64()%(unsigned long long)(N-i+1)); int t=perm[i];perm[i]=perm[j];perm[j]=t; S[i]=perm[i]; pos[S[i]]=i; }
        // restore x to bestx
        int diff=0;
        for(int p=1;p<=N;p++) if(x[p]!=bestx[p]){ do_flip(p); diff++; }
        E=bestE;
        for(int i=1;i<=K;i++) tabu[i]=0;
        long long rbE=E; memcpy(rbx,bestx,sizeof(int)*(N+1));
        for(long long it=1; it<=inner; it++){
            long long bd=(long long)1<<62; int bi=0;
            for(int i=1;i<=K;i++){ int p=S[i]; long long d=-4LL*x[p]*g[p];
                if(d<bd && (tabu[i]<=it || E+d<bestE)){ bd=d; bi=i; } }
            if(!bi){ for(int i=1;i<=K;i++) tabu[i]=0; continue; }
            int p=S[bi];
            E+=bd; 
            { int dd=-2*x[p]; x[p]=-x[p]; for(int i=1;i<=K;i++){ int q=S[i]; if(q!=p) g[q]+=(long long)b[p][q]*dd; } 
              // also update g for non-S? not needed until restore; but restore uses do_flip which uses x only -> ok
            }
            tabu[bi]=it+tenbase+(int)(rnd64()%7);
            if(E<rbE){ rbE=E; memcpy(rbx,x,sizeof(int)*(N+1)); }
        }
        done+=inner;
        if(rbE<bestE){ bestE=rbE; memcpy(bestx,rbx,sizeof(int)*(N+1));
            if(rbE<bestE_overall){ bestE_overall=rbE; memcpy(obx,rbx,sizeof(int)*(N+1)); savef(OUTF,obx); fprintf(stderr,"round %d best %lld\n",round,bestE_overall); }
        }
        // sync g fully to bestx
        for(int p=1;p<=N;p++) x[p]=bestx[p];
        compute_g();
        E=bestE;
    }
    printf("%lld\n",bestE_overall);
    return 0;
}

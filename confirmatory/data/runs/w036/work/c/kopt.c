#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int b[N+1][N+1];
static long long a[N+1];
static int x[N+1], bestx[N+1];
static long long g[N+1];
static long long curE, bestE;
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
static void savef(const char*fn){ FILE*f=fopen(fn,"w"); for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
    unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
    int K=argc>2?atoi(argv[2]):16;
    long long rounds=argc>3?atoll(argv[3]):100000;
    OUTF=argc>4?argv[4]:"/work/c/K.txt";
    char*initf=argc>5?argv[5]:"";
    int kickProb=argc>6?atoi(argv[6]):0;   // percent chance to accept worse/plateau
    rs=seed*2654435761u+12345; if(!rs)rs=1;
    build();
    if(strlen(initf)>0){ FILE*f=fopen(initf,"r"); int c,k=0;
        while((c=fgetc(f))!=EOF&&k<N){ if(c=='+'){k++;x[k]=1;} else if(c=='-'){k++;x[k]=-1;} } fclose(f); }
    else for(int p=1;p<=N;p++) x[p]=(rnd64()&1)?1:-1;
    compute_g(); curE=energy(x); bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1)); savef(OUTF);
    static int perm[N+1]; int *S=malloc(sizeof(int)*(K+1)); int *mask=malloc(sizeof(int)*(K+1));
    static long long gl[N+1]; static int xs[N+1]; static int idxs[N+1];
    long long total=1LL<<K;
    for(long long rd=0;rd<rounds;rd++){
        for(int p=1;p<=N;p++) perm[p]=p;
        for(int i=1;i<=K;i++){ int j=i+(int)(rnd64()%(unsigned long long)(N-i+1)); int t=perm[i];perm[i]=perm[j];perm[j]=t; S[i]=perm[i]; }
        for(int i=1;i<=K;i++){ gl[i]=g[S[i]]; xs[i]=x[S[i]]; }
        // local field gl[i] must include intra-subset contributions: g[] already includes them (full g). yes g[p]=sum_{q!=p} b x_q
        long long E=curE, bestLocal=E; int bestMask=0, curMask=0;
        for(long long s=1;s<total;s++){
            int pos=__builtin_ctzll((unsigned long long)s)+1;
            // flip pos
            int p=S[pos];
            E += -4LL*xs[pos]*gl[pos];
            xs[pos]=-xs[pos]; curMask^=1<<(pos-1);
            int d=-2*(xs[pos]* -1); // not used
            (void)d;
            // update gl for others: gl[q] += b[q][p] * (-2*x_old) where x_old=-xs[pos]
            int delta = -2*(-xs[pos]);
            for(int i=1;i<=K;i++) if(i!=pos) gl[i]+=(long long)b[S[i]][p]*delta;
            if(E<bestLocal){ bestLocal=E; bestMask=curMask; }
        }
        // apply bestMask (as flips from current x)
        if(bestLocal<curE || (kickProb>0 && (rnd64()%100)<(unsigned long long)kickProb)){
            int m = (bestLocal<curE)? bestMask : (int)(rnd64()%(unsigned long long)total);
            long long E2=curE;
            for(int i=1;i<=K;i++) if(m&(1<<(i-1))){ E2+=-4LL*x[S[i]]*g[S[i]]; do_flip(S[i]); }
            curE=E2;
            if(curE<bestE){ bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1)); savef(OUTF); fprintf(stderr,"rd %lld best %lld\n",rd,bestE); }
        }
        if(curE>bestE+ (long long)(0.02*bestE)+30){ memcpy(x,bestx,sizeof(int)*(N+1)); compute_g(); curE=bestE; }
    }
    printf("%lld\n",bestE);
    return 0;
}

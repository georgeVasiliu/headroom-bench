#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int b[N+1][N+1];
static long long a[N+1];
static int x[N+1], bestx[N+1], cur_bx[N+1];
static long long g[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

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
static void do_flip(int p){
    int d=-2*x[p]; x[p]=-x[p];
    for(int q=1;q<=N;q++) if(q!=p) g[q]+=(long long)b[p][q]*d;
}
static void save(const char*fn){
    FILE*f=fopen(fn,"w"); for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f); fputc('\n',f); fclose(f);
}
// full 2-opt descent
static long long twoopt(long long E){
    int improved=1;
    while(improved){
        improved=0; long long bd=0; int bp=0,bq=0;
        for(int p=1;p<=N;p++){
            long long dp=-4LL*x[p]*g[p];
            for(int q=p+1;q<=N;q++){
                long long dq=-4LL*x[q]*g[q];
                long long d=dp+dq+8LL*b[p][q]*x[p]*x[q];
                if(d<bd){bd=d;bp=p;bq=q;}
            }
        }
        if(bp){ E+=bd; do_flip(bp); do_flip(bq); improved=1; }
    }
    return E;
}
int main(int argc,char**argv){
    unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
    long long iters=argc>2?atoll(argv[2]):2000000;
    int tenure=argc>3?atoi(argv[3]):15;
    int restarts=argc>4?atoi(argv[4]):4;
    char*outf=argc>5?argv[5]:"best.txt";
    char*initf=argc>6?argv[6]:"";
    rs=seed*2654435761u+12345; if(!rs)rs=1;
    build(); bestE=(long long)1<<62;
    for(int r=0;r<restarts;r++){
        if(r==0&&strlen(initf)>0){
            FILE*f=fopen(initf,"r"); int c,k=0;
            while((c=fgetc(f))!=EOF&&k<N){ if(c=='+'){k++;x[k]=1;} else if(c=='-'){k++;x[k]=-1;} } fclose(f);
        } else for(int p=1;p<=N;p++) x[p]=(rnd64()&1)?1:-1;
        compute_g(); long long E=energy(x);
        E=twoopt(E);
        if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1)); save(outf);}
        static int tabu[N+1]; for(int p=1;p<=N;p++) tabu[p]=0;
        long long stall=0, lastimp=0;
        for(long long it=1; it<=iters; it++){
            long long bd=(long long)1<<62; int bp=0;
            for(int p=1;p<=N;p++){
                long long d=-4LL*x[p]*g[p];
                if(d<bd){ if(tabu[p]<=it || E+d<bestE){ bd=d; bp=p; } }
            }
            if(!bp){ memset(tabu,0,sizeof tabu); continue; }
            E+=bd; do_flip(bp); tabu[bp]=it+tenure+(int)(rnd64()%5);
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); save(outf); lastimp=it; }
            if(it-lastimp>20000){
                // perturb: restart from best with random flips
                memcpy(x,bestx,sizeof(int)*(N+1)); compute_g(); E=bestE;
                int k=1+(int)(rnd64()%40);
                for(int t=0;t<k;t++){ int p=1+(int)(rnd64()%N); E+=-4LL*x[p]*g[p]; do_flip(p); }
                memset(tabu,0,sizeof tabu); lastimp=it;
            }
        }
        E=twoopt(E); if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save(outf);}
        fprintf(stderr,"restart %d E=%lld best=%lld\n",r,E,bestE);
    }
    printf("%lld\n",bestE);
    return 0;
}

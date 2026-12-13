#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int b[N+1][N+1];
static long long a[N+1];
static int x[N+1];
static long long g[N+1];
static int bestx[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

void build(){
    for(int p=1;p<=N;p++) a[p]=0;
    for(int d=1;d<=N;d++){
        int L=N/d;
        for(int i=1;i<=L;i++) a[i*d] += (long long)(L-i+1);
        for(int i=1;i<=L;i++) for(int j=i+1;j<=L;j++) b[i*d][j*d] += L-j+1;
    }
    for(int p=1;p<=N;p++) for(int q=p+1;q<=N;q++) b[q][p]=b[p][q];
}
long long energy(int *xx){
    long long E=0;
    for(int p=1;p<=N;p++) E+=a[p];
    for(int p=1;p<=N;p++) for(int q=p+1;q<=N;q++) if(xx[p]==xx[q]) E+=2LL*b[p][q]; else E-=2LL*b[p][q];
    return E;
}
void compute_g(){
    for(int p=1;p<=N;p++){
        long long s=0;
        for(int q=1;q<=N;q++) if(q!=p) s+=(long long)b[p][q]*x[q];
        g[p]=s;
    }
}
void do_flip(int p){
    int d=-2*x[p];
    x[p]=-x[p];
    for(int q=1;q<=N;q++) if(q!=p) g[q]+=(long long)b[p][q]*d;
}
int main(int argc,char**argv){
    // args: seed sweeps T0 T1 restarts initfile outfile
    unsigned long long seed=argc>1?strtoull(argv[1],0,10):1;
    long long sweeps=argc>2?atoll(argv[2]):20000;
    double T0=argc>3?atof(argv[3]):20.0;
    double T1=argc>4?atof(argv[4]):0.2;
    int restarts=argc>5?atoi(argv[5]):1;
    char*initf=argc>6?argv[6]:"";
    char*outf=argc>7?argv[7]:"best.txt";
    rs=seed*2654435761u+12345; if(!rs)rs=1;
    build();
    bestE=(long long)1<<62;
    for(int r=0;r<restarts;r++){
        if(r==0 && strlen(initf)>0){
            FILE*f=fopen(initf,"r"); int c,k=0;
            while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){k++;x[k]=1;} else if(c=='-'){k++;x[k]=-1;} }
            fclose(f);
        } else {
            for(int p=1;p<=N;p++) x[p]=(rnd64()&1)?1:-1;
        }
        compute_g();
        long long E=energy(x);
        long long be=E; int bx[N+1]; memcpy(bx,x,sizeof(int)*(N+1));
        long long total=sweeps;
        for(long long s=0;s<total;s++){
            double T=T0*pow(T1/T0,(double)s/(double)total);
            for(int t=0;t<N;t++){
                int p=1+(int)(rnd64()%N);
                long long delta=-4LL*x[p]*g[p];
                if(delta<=0 || rnd()<exp(-(double)delta/T)){
                    E+=delta; do_flip(p);
                    if(E<be){be=E;memcpy(bx,x,sizeof(int)*(N+1));}
                }
            }
        }
        if(be<bestE){bestE=be;memcpy(bestx,bx,sizeof(int)*(N+1));}
        FILE*f=fopen(outf,"w");
        for(int p=1;p<=N;p++) fputc(bestx[p]==1?'+':'-',f);
        fputc('\n',f); fclose(f);
        fprintf(stderr,"restart %d: be=%lld best=%lld\n",r,be,bestE);
    }
    // exact verify best
    fprintf(stderr,"FINAL bestE=%lld\n",bestE);
    printf("%lld\n",bestE);
    return 0;
}

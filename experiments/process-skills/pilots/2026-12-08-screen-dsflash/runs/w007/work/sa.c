#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define MAXDIV 32

static int x[N+1];
static int M[N+1];
static int off[N+2];
static int S[5200];
static long long P[5200];   /* P[off[d]+m] = sum_{t<=m} S[t] */
static int dv[N+1][MAXDIV];
static int ndv[N+1];

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static long long total_S(int d){ return P[off[d]+M[d]]; }

static long long computeE(void){
    long long e=0;
    for(int d=1;d<=N;d++){
        int m=M[d]; int b=off[d];
        long long t=0;
        for(int i=1;i<=m;i++){ e+=(long long)S[b+i]*S[b+i]; } (void)t;
    }
    return e;
}

static void build(void){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]+1; }
    for(int d=1;d<=N;d++){
        int m=M[d]; int b=off[d];
        long long t=0, p=0;
        for(int i=1;i<=m;i++){ t+=x[i*d]; S[b+i]=(int)t; p+=t; P[b+i]=p; }
        P[b+0]=0;
    }
    for(int j=1;j<=N;j++) ndv[j]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) dv[i][ndv[i]++]=d;
}

static double temp(double frac){ return 400.0*pow(0.002,frac)+0.02; }

int main(int argc,char**argv){
    double seconds = (argc>1)? atof(argv[1]) : 10.0;
    rs ^= (unsigned long long)time(NULL)*2654435761ULL + (argc>2? atoi(argv[2]):0)*7919ULL;
    for(int i=0;i<64;i++) rnd();
    for(int i=1;i<=N;i++) x[i] = (rnd()&1)? 1:-1;
    /* seed from file if exists */
    if(argc>3){
        FILE*f=fopen(argv[3],"r");
        if(f){
            int c,i=1;
            while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
            fclose(f);
            if(i!=N+1){ for(int i2=1;i2<=N;i2++) x[i2]=(rnd()&1)?1:-1; }
        }
    }
    build();
    long long E=computeE();
    long long bestE=E;
    static int bx[N+1];
    memcpy(bx,x,sizeof(x));
    clock_t c0=clock();
    long long it=0;
    double secs=seconds;
    while(1){
        it++;
        if((it&1023)==0){
            double el=(double)(clock()-c0)/CLOCKS_PER_SEC;
            if(el>secs) break;
        }
        double frac = (double)(clock()-c0)/CLOCKS_PER_SEC/secs;
        if(frac>1) frac=1;
        /* long long-based temp to avoid clock too often */
        int j = 1 + (int)(rnd()%(N));
        int dx = -2*x[j];
        long long delta=0;
        int nd=ndv[j];
        int ks[MAXDIV];
        for(int q=0;q<nd;q++){
            int d=dv[j][q]; int k=j/d; ks[q]=k;
            int b=off[d];
            long long sumS = P[b+M[d]] - P[b+k-1];
            int cnt = M[d]-k+1;
            delta += 2*dx*sumS + 4LL*cnt;
        }
        int acc=0;
        if(delta<=0) acc=1;
        else {
            double T=temp(frac);
            if((double)(rnd()>>11)*(1.0/9007199254740992.0) < exp(-(double)delta/T)) acc=1;
        }
        if(acc){
            x[j]+=dx;
            E+=delta;
            for(int q=0;q<nd;q++){
                int d=dv[j][q]; int k=ks[q]; int b=off[d]; int m=M[d];
                for(int t=k;t<=m;t++){ S[b+t]+=dx; P[b+t]+= (long long)dx*(t-k+1); }
            }
            if(E<bestE){
                bestE=E; memcpy(bx,x,sizeof(x));
                FILE*f=fopen("/work/best.txt","w");
                for(int i=1;i<=N;i++) fputc(bx[i]==1?'+':'-',f);
                fputc('\n',f); fclose(f);
                FILE*g=fopen("/work/bestval.txt","w"); fprintf(g,"%lld\n",bestE); fclose(g);
            }
        }
    }
    printf("iters %lld bestE %lld E %lld\n",it,bestE,E);
    FILE*f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(bx[i]==1?'+':'-',f);
    fputc('\n',f); fclose(f);
    return 0;
}

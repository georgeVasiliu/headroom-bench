#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int x[N+1];
static int P[N+1][N+1];   /* P[d][i] */
static int divs[N+1][40];
static int ndiv[N+1];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd64(void){
    rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;
}
static inline double rnd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static void init_tables(void){
    for(int d=1;d<=N;d++) ndiv[d]=0;
    for(int d=1;d<=N;d++) for(int j=d;j<=N;j+=d) divs[j][ndiv[j]++]=d;
}

static long long fullE(void){
    long long e=0;
    for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}
    return e;
}

static void build(void){
    E=0;
    for(int d=1;d<=N;d++){
        int t=0; P[d][0]=0;
        int k=N/d;
        for(int i=1;i<=k;i++){t+=x[i*d];P[d][i]=t;E+=(long long)t*t;}
    }
}

/* returns delta of E when x[j] flipped; updates P and E */
static long long flip(int j){
    int delta=-2*x[j];
    long long dE=0;
    int *dv=divs[j];
    for(int q=0;q<ndiv[j];q++){
        int d=dv[q]; int i0=j/d; int k=N/d;
        int *pd=P[d];
        for(int i=i0;i<=k;i++){
            int old=pd[i]; int nw=old+delta; pd[i]=nw;
            dE += (long long)nw*nw - (long long)old*old;
        }
    }
    x[j]+=delta; E+=dE;
    return dE;
}

int main(int argc,char**argv){
    long long seed = argc>1?atoll(argv[1]):12345;
    long long iters = argc>2?atoll(argv[2]):10000000LL;
    int mode = argc>3?atoi(argv[3]):0;
    const char*outf = argc>4?argv[4]:"best.txt";
    init_tables();
    rs = (unsigned long long)seed*88172645463325252ULL + 0x9E3779B97F4A7C15ULL;
    for(int i=0;i<50;i++) rnd64();

    /* init */
    if(mode==0){
        for(int i=1;i<=N;i++) x[i]= (i&1)? 1 : -1;
    } else if(mode==1){
        for(int i=1;i<=N;i++) x[i]= (rnd64()&1)? 1:-1;
    } else if(mode==2){
        /* ruler-ish: (-1)^i */
        for(int i=1;i<=N;i++) x[i]= (i&1)? 1:-1;
    } else {
        FILE*f=fopen("seed.txt","r");
        if(f){ for(int i=1;i<=N;i++){int c=fgetc(f); while(c!='+'&&c!='-') c=fgetc(f); x[i]= c=='+'?1:-1;} fclose(f);}
        else for(int i=1;i<=N;i++) x[i]= (i&1)?1:-1;
    }
    build();
    long long bestE=E; int bestx[N+1]; memcpy(bestx,x,sizeof(x));

    double T = 20.0, Tmin=0.05;
    long long chunk = iters/60; if(chunk<1000) chunk=1000;
    double cool = pow(Tmin/T, 1.0/60.0);
    long long done=0;
    int noimp=0;
    while(done<iters){
        long long end = done+chunk; if(end>iters) end=iters;
        double tab[4096];
        for(int k=0;k<4096;k++) tab[k]=exp(-(double)k/T);
        for(long long it=done; it<end; it++){
            int j = (int)(rnd64()%N)+1;
            long long dE = flip(j);
            if(dE<=0){}
            else {
                double p = (dE<4096)? tab[dE] : 0.0;
                if(rnd()<p){ /* keep */ }
                else { flip(j); }
            }
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
                FILE*f=fopen(outf,"w");
                for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
                fputc('\n',f); fclose(f);
                noimp=0;
            }
        }
        done=end;
        T*=cool;
        if(T<Tmin) T=Tmin;
    }
    /* restore best, then greedy descent */
    memcpy(x,bestx,sizeof(x)); build();
    /* final: greedy descent to local optimum */
    int improved=1;
    while(improved){
        improved=0;
        for(int j=1;j<=N;j++){
            long long dE=flip(j);
            if(dE<0){improved=1;}
            else flip(j);
        }
        if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x));
            FILE*f=fopen(outf,"w");
            for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
            fputc('\n',f); fclose(f);}
    }
    printf("seed=%lld iters=%lld E=%lld best=%lld\n",seed,iters,E,bestE);
    /* write best */
    FILE*f=fopen(outf,"w");
    for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    /* sanity check */
    memcpy(x,bestx,sizeof(x));
    printf("verify E=%lld fullE=%lld\n",E,fullE());
    return 0;
}

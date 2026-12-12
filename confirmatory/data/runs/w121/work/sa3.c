#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int x[N+1];
static int P[N+1][N+1];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }

static long long fullE(void){ long long e=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}} return e; }
static void build(void){ E=0; for(int d=1;d<=N;d++){ int t=0;P[d][0]=0; int k=N/d; for(int i=1;i<=k;i++){t+=x[i*d];P[d][i]=t;E+=(long long)t*t;} } }

static long long blockflip(int l,int r){
    long long dE=0;
    for(int d=1;d<=N;d++){
        int i1=(l+d-1)/d, i2=r/d, k=N/d;
        if(i1>i2||i1>k) continue;
        int *pd=P[d]; int s=0;
        for(int i=i1;i<=i2;i++){ s+=x[i*d]; int old=pd[i]; int nw=old-2*s; pd[i]=nw; dE+=(long long)nw*nw-(long long)old*old; }
        int sh=-2*s;
        if(sh) for(int i=i2+1;i<=k;i++){ int old=pd[i]; int nw=old+sh; pd[i]=nw; dE+=(long long)nw*nw-(long long)old*old; }
    }
    for(int i=l;i<=r;i++) x[i]=-x[i];
    E+=dE; return dE;
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    long long iters=argc>2?atoll(argv[2]):1000000LL;
    double T0=argc>3?atof(argv[3]):300.0;
    double Tmin=argc>4?atof(argv[4]):0.5;
    int initmode=argc>5?atoi(argv[5]):0;
    const char*outf=argc>6?argv[6]:"best.txt";
    int maxpow=argc>7?atoi(argv[7]):6;
    rs=(unsigned long long)seed*88172645463325252ULL+0x9E3779B97F4A7C15ULL;
    for(int i=0;i<50;i++) rnd64();
    if(initmode==0){ for(int i=1;i<=N;i++) x[i]=(i&1)?1:-1; }
    else if(initmode==1){ for(int i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; }
    else { FILE*f=fopen("seed.txt","r"); int ok=0; if(f){int c,i=1; while(i<=N&&(c=fgetc(f))!=EOF){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); if(i>N)ok=1;} if(!ok) for(int i=1;i<=N;i++) x[i]=(i&1)?1:-1; }
    build();
    long long bestE=E; static int bestx[N+1]; memcpy(bestx,x,sizeof(x));
    int nchunk=100;
    long long chunk=iters/nchunk; if(chunk<1000)chunk=1000;
    double cool=pow(Tmin/T0,1.0/nchunk);
    double T=T0; long long done=0;
    while(done<iters){
        long long end=done+chunk; if(end>iters)end=iters;
        static double tab[16384];
        for(int k=0;k<16384;k++) tab[k]=exp(-(double)k/T);
        for(long long it=done;it<end;it++){
            int pw=(int)(rnd64()%(maxpow+1));
            int len=1<<pw;
            int nb=N/len;
            int l=1+len*(int)(rnd64()%nb);
            int r=l+len-1;
            long long dE=blockflip(l,r);
            if(dE>0){ double p=(dE<16384)?tab[dE]:0.0; if(!(rnd()<p)) blockflip(l,r); }
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
                FILE*g=fopen(outf,"w"); for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',g); fputc('\n',g); fclose(g); }
        }
        done=end; T*=cool; if(T<Tmin)T=Tmin;
    }
    memcpy(x,bestx,sizeof(x)); build();
    int improved=1;
    while(improved){ improved=0;
        for(int j=1;j<=N;j++){ long long dE=blockflip(j,j); if(dE<0)improved=1; else blockflip(j,j);} }
    if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x));}
    printf("seed=%lld E=%lld best=%lld full=%lld\n",seed,E,bestE,fullE());
    FILE*g=fopen(outf,"w"); for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
    return 0;
}

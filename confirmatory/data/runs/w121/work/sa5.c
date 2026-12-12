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

/* flip [l1,r1] (and [l2,r2] if l2>0) ; l2>r1 assumed */
static long long flipmulti(int l1,int r1,int l2,int r2){
    long long dE=0;
    int rl = l2? r2 : r1;
    for(int d=1;d<=N;d++){
        int i1=(l1+d-1)/d;
        int k=N/d;
        if(i1>k) continue;
        int iend=rl/d;
        if(iend>k) iend=k;
        int *pd=P[d];
        int c=0;
        for(int i=i1;i<=iend;i++){
            int idx=i*d;
            if(idx<=r1){ if(idx>=l1) c+=x[idx]; }
            else if(l2 && idx>=l2 && idx<=r2) c+=x[idx];
            if(c){ int old=pd[i]; int nw=old-2*c; pd[i]=nw; dE+=(long long)nw*nw-(long long)old*old; }
        }
        if(c){
            for(int i=iend+1;i<=k;i++){ int old=pd[i]; int nw=old-2*c; pd[i]=nw; dE+=(long long)nw*nw-(long long)old*old; }
        }
    }
    for(int i=l1;i<=r1;i++) x[i]=-x[i];
    if(l2) for(int i=l2;i<=r2;i++) x[i]=-x[i];
    E+=dE; return dE;
}

static long long trymove(int typ){
    int l1,r1,l2=0,r2=0;
    if(typ==0){
        l1=r1=1+(int)(rnd64()%N);
    } else if(typ==1){
        int i=1+(int)(rnd64()%N);
        int lim=N-i; if(lim<1) return 0;
        int dd;
        int r3=(int)(rnd64()%100);
        if(r3<50){ dd=1+(int)(rnd64()%8); if(dd>lim) dd=lim; }
        else if(r3<85){ dd=1+(int)(rnd64()%40); if(dd>lim) dd=lim; }
        else { dd=1+(int)(rnd64()%lim); }
        l1=i; r1=i; l2=i+dd; r2=i+dd;
    } else {
        int pw=1+(int)(rnd64()%7);
        int len=1<<pw; if(len>N) len=N;
        int nb=N/len; if(nb<1){len=1;nb=N;}
        int l=1+len*(int)(rnd64()%nb);
        l1=l; r1=l+len-1;
    }
    return flipmulti(l1,r1,l2,r2);
}

static int bestx[N+1]; static long long bestE;
static const char*outf;
static void savebest(void){
    bestE=E; memcpy(bestx,x,sizeof(x));
    FILE*g=fopen(outf,"w"); for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    long long iters=argc>2?atoll(argv[2]):1000000LL;
    double T0=argc>3?atof(argv[3]):100.0;
    double Tmin=argc>4?atof(argv[4]):0.5;
    outf=argc>5?argv[5]:"best.txt";
    int cycles=argc>6?atoi(argv[6]):5;
    rs=(unsigned long long)seed*88172645463325252ULL+0x9E3779B97F4A7C15ULL;
    for(int i=0;i<50;i++) rnd64();
    { FILE*f=fopen("seed.txt","r"); int ok=0; if(f){int c,i=1; while(i<=N&&(c=fgetc(f))!=EOF){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1;} fclose(f); if(i>N)ok=1;}
      if(!ok) for(int i=1;i<=N;i++) x[i]=(i&1)?1:-1; }
    build(); bestE=E; memcpy(bestx,x,sizeof(x)); savebest();
    int nchunk=40*cycles;
    long long chunk=iters/nchunk; if(chunk<1000)chunk=1000;
    double cool=pow(Tmin/T0,1.0/40.0);
    double T=T0; long long done=0;
    while(done<iters){
        long long end=done+chunk; if(end>iters)end=iters;
        static double tab[16384];
        for(int k=0;k<16384;k++) tab[k]=exp(-(double)k/T);
        for(long long it=done;it<end;it++){
            int r3=(int)(rnd64()%100);
            int typ = (r3<25)?0:((r3<70)?1:2);
            long long dE=trymove(typ);
            if(dE>0){ double p=(dE<16384)?tab[dE]:0.0; if(!(rnd()<p)) trymove(typ); }
            if(E<bestE) savebest();
        }
        done=end; T*=cool; if(T<Tmin)T=Tmin;
        if(done==iters) break;
        /* reset at cycle boundary */
        int idx=(int)(done/chunk);
        if(idx%40==0){ T=T0; }
    }
    /* ---- ILS: SA + full descent + ruin & recreate ---- */
    memcpy(x,bestx,sizeof(x)); build();
    int rounds=0;
    while(rounds<40){
        rounds++;
        /* full descent: singles, pairs(all), dyadic blocks */
        int improved=1,pass=0;
        while(improved && pass<8){
            improved=0; pass++;
            for(int j=1;j<=N;j++){ long long dE=flipmulti(j,j,0,0); if(dE<0)improved=1; else flipmulti(j,j,0,0); }
            if(E<bestE) savebest();
            for(int i=1;i<=N;i++) for(int j=i+1;j<=N;j++){ long long dE=flipmulti(i,i,j,j); if(dE<0)improved=1; else flipmulti(i,i,j,j); }
            if(E<bestE) savebest();
            for(int pw=1;pw<=6;pw++){ int len=1<<pw; int nb=N/len;
                for(int q=0;q<nb;q++){ int l=1+len*q; int r=l+len-1; long long dE=flipmulti(l,r,0,0); if(dE<0)improved=1; else flipmulti(l,r,0,0);} }
            if(E<bestE) savebest();
        }
        if(E>bestE){ memcpy(x,bestx,sizeof(x)); build(); }
        /* ruin: flip a few random blocks */
        int nfl=1+(int)(rnd64()%4);
        for(int q=0;q<nfl;q++){
            int i=1+(int)(rnd64()%N); int j=i+(int)(rnd64()%20); if(j>N)j=N;
            flipmulti(i,j,0,0);
        }
        /* short SA */
        double T=60.0;
        long long its=600000;
        static double tab[16384];
        for(int k=0;k<16384;k++) tab[k]=exp(-(double)k/T);
        for(long long it=0;it<its;it++){
            if(it%60000==0){ T*=0.6; for(int k=0;k<16384;k++) tab[k]=exp(-(double)k/T); }
            int r3=(int)(rnd64()%100);
            int typ=(r3<20)?0:((r3<70)?1:2);
            long long dE=trymove(typ);
            if(dE>0){ double p=(dE<16384)?tab[dE]:0.0; if(!(rnd()<p)) trymove(typ); }
            if(E<bestE) savebest();
        }
    }
    printf("seed=%lld E=%lld best=%lld full=%lld\n",seed,E,bestE,fullE());
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 700
static int N;
static int x[MAXN+1];
static int divs[MAXN+1][32];
static int ndiv[MAXN+1];
static int ncnt[MAXN+1];
static int off[MAXN+1];
static int S[MAXN*8];
static int suf[MAXN*8];
static long long Ec[MAXN+1];
static long long E;
static int bestx[MAXN+1];
static long long bestE;
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }

static void rebuild(int d){
    int o=off[d], n=ncnt[d], s=0; long long c=0;
    for(int m=1;m<=n;m++){ s+=x[d*m]; S[o+m]=s; c+=(long long)s*s; }
    int acc=0;
    for(int m=n;m>=1;m--){ acc+=S[o+m]; suf[o+m]=acc; }
    Ec[d]=c;
}
static void full(void){ E=0; for(int d=1;d<=N;d++){ rebuild(d); E+=Ec[d]; } }

/* compute delta of flipping p (no state change) */
static inline long long deltaOf(int p, int v){
    long long delta=0; int nd=ndiv[p];
    for(int k=0;k<nd;k++){ int d=divs[p][k]; int j=p/d; int o=off[d];
        delta += -4LL*v*suf[o+j] + 4LL*(ncnt[d]-j+1); }
    return delta;
}
static inline void applyFlip(int p,int v){
    int nd=ndiv[p];
    x[p]=-v;
    for(int k=0;k<nd;k++){ int d=divs[p][k]; rebuild(d); }
}

static int perm[MAXN+1];
static void localsearch(void){
    int improved=1;
    while(improved){ improved=0;
        for(int i=1;i<=N;i++) perm[i]=i;
        for(int i=N;i>1;i--){ int j=1+ri(i); int t=perm[i];perm[i]=perm[j];perm[j]=t; }
        for(int k=1;k<=N;k++){ int p=perm[k]; int v=x[p];
            long long delta=deltaOf(p,v);
            if(delta<0){ applyFlip(p,v); E+=delta; improved=1; }
        }
    }
}

static void save(void){
    FILE*f=fopen("best_opt.txt","w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    double TL=atof(argv[1]); rs=strtoull(argv[2],0,10); N=atoi(argv[3]);
    double TSTART=argc>4?atof(argv[4]):40000.0;
    const char* initf = argc>5?argv[5]:0;
    if(!rs) rs=88172645463325252ULL;
    int o=0;
    for(int d=1;d<=N;d++){ ndiv[d]=0; for(int k=1;k<=d;k++) if(d%k==0) divs[d][ndiv[d]++]=k; ncnt[d]=N/d; off[d]=o; o+=ncnt[d]+1; }
    bestE=(long long)1e18; double t0=now(); int rounds=0;
    int haveInit=0;
    if(initf){ FILE*f=fopen(initf,"r"); if(f){ char c; int i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} } fclose(f); if(i==N+1) haveInit=1; } }
    if(haveInit){ full(); bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); fprintf(stderr,"init E=%lld\n",E); save(); }
    while(now()-t0<TL){
        if(!(haveInit && rounds==0)){
            int ph=ri(2);
            for(int i=1;i<=N;i++) x[i]=((i+ph)&1)?1:-1;
            int nf=ri(20); for(int k=0;k<nf;k++){int p=1+ri(N); x[p]=-x[p];}
            full();
        } else { /* restart from best with perturbation */
            memcpy(x,bestx,sizeof(int)*(N+1));
            int nf=30+ri(60); for(int k=0;k<nf;k++){int p=1+ri(N); x[p]=-x[p];}
            full();
        }
        double T0c=TSTART*(0.5+ur()), T1c=0.5;
        long long steps=(long long)6000000;
        double T=T0c, cool=pow(T1c/T0c,1.0/(double)steps);
        for(long long it=0; it<steps; it++){
            int p=1+ri(N); int v=x[p];
            long long delta=deltaOf(p,v);
            if(delta<=0 || ur()<exp(-(double)delta/T)){ applyFlip(p,v); E+=delta; }
            T*=cool;
            if((it&0xFFFF)==0 && now()-t0>TL) break;
        }
        localsearch();
        if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
            fprintf(stderr,"  E=%lld t=%.1f\n",bestE,now()-t0); fflush(stderr); save();
        }
        rounds++;
    }
    fprintf(stderr,"bestE=%lld rounds=%d\n",bestE,rounds);
    return 0;
}

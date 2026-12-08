#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 33
#define NP 528
static int p[N], cnt[N+1][65], distinct;
static int bestp[N]; static const char*outp;
static unsigned long long rs;
static inline unsigned long long xr(void){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xr()%(unsigned)n);}
static inline double rndd(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}
static inline int swapdo(int a,int b){
    static int ai[70],bi[70]; int na=0,i;
    for(i=0;i<N;i++){ if(i==a)continue; ai[na]=i<a?i:a; bi[na]=i<a?a:i; na++; }
    for(i=0;i<N;i++){ if(i==b)continue; int lo=i<b?i:b,hi=i<b?b:i; if(lo==a||hi==a)continue; ai[na]=lo;bi[na]=hi;na++; }
    for(i=0;i<na;i++){int dx=bi[i]-ai[i],D=p[bi[i]]-p[ai[i]]+32; if(--cnt[dx][D]==0)distinct--;}
    int t=p[a];p[a]=p[b];p[b]=t;
    for(i=0;i<na;i++){int dx=bi[i]-ai[i],D=p[bi[i]]-p[ai[i]]+32; if(cnt[dx][D]++==0)distinct++;}
    return distinct;
}
static void rebuild(void){int i,j;memset(cnt,0,sizeof(cnt));distinct=0;
 for(i=0;i<N;i++)for(j=i+1;j<N;j++){int dx=j-i,D=p[j]-p[i]+32;if(cnt[dx][D]++==0)distinct++;}}
static void save(void){FILE*f=fopen(outp,"w");int i;for(i=0;i<N;i++)fprintf(f,"%d ",p[i]);fprintf(f,"\n");fclose(f);}
static int coll[N*N],ncoll;
static void rebuildcoll(void){int a,b,n=0;for(a=0;a<N;a++)for(b=a+1;b<N;b++){int dx=b-a,D=p[b]-p[a]+32;if(cnt[dx][D]>1)coll[n++]=a*N+b;}ncoll=n;}
int main(int argc,char**argv){
    double tlim=argc>1?atof(argv[1]):10.0; long seed=argc>2?atol(argv[2]):1;
    outp=argc>3?argv[3]:"/work/sa_best.txt";
    double T0=argc>4?atof(argv[4]):0.5, T1=argc>5?atof(argv[5]):0.03;
    long L=argc>6?atol(argv[6]):50000;
    const char*inp=argc>7?argv[7]:"/work/sol503.txt";
    int pert=argc>8?atoi(argv[8]):4;
    rs=(unsigned long long)seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL;
    FILE*f=fopen(inp,"r");int i;for(i=0;i<N;i++) if(fscanf(f,"%d",&p[i])!=1) return 1; fclose(f);
    rebuild(); int best=distinct; memcpy(bestp,p,sizeof(p)); save();
    fprintf(stderr,"start %d\n",distinct);
    clock_t t0=clock(); long it=0; int cycle=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim && best<NP){
        cycle++;
        memcpy(p,bestp,sizeof(p)); rebuild();
        int k=1+rnd(pert);
        for(i=0;i<k;i++){int a=rnd(N),b=rnd(N); if(a!=b) swapdo(a,b);}
        rebuildcoll();
        long j;
        for(j=0;j<L;j++){
            double T=T0*pow(T1/T0,(double)(j%L)/(double)L);
            if(j%32==0) rebuildcoll();
            int a,b;
            if(ncoll>0 && (xr()&1)){
                int e=coll[rnd(ncoll)]; int x=e/N,y=e%N;
                a=(xr()&1)?x:y; b=rnd(N);
            } else { a=rnd(N); b=rnd(N); }
            if(a==b) continue;
            int prev=distinct;
            int now=swapdo(a,b);
            int d=now-prev;
            if(d<0){
                if(-d>30 || rndd()>=exp((double)d/T)) { swapdo(a,b); continue; }
            }
            if(distinct>best){best=distinct;memcpy(bestp,p,sizeof(p));save();fprintf(stderr,"%d cyc%d\n",best,cycle);fflush(stderr);}
            it++;
            if(best>=NP)break;
        }
    }
    fprintf(stderr,"cycles %d iters %ld best %d\n",cycle,it,best);
    return 0;
}

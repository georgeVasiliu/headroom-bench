/* memetic: population + uniform crossover + tabu refinement */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define OFF 400
#define POP 10

static int a[N+2], bb[4*200+8];
static long long C[N+2];
static int tabu[N+2], bestloc[N+2], bestA[N+2];
static long long bestE=1000000000000LL;
static unsigned long long rs;
static double T0, TLIM;
static long long iters=0;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }
static double cpu(void){ return (double)clock()/CLOCKS_PER_SEC; }
static void syncbb(void){ memset(bb,0,sizeof(bb)); for(int i=1;i<=N;i++) bb[OFF+i]=a[i]; }

static long long computeE(void){
    long long E=0;
    for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; }
    return E;
}
static void save(const char*path,long long E){
    FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    printf("E=%lld score=%lld\n",E,(long long)(15842000000LL/E)); fflush(stdout);
}
static inline long long dfull(int j){
    const int*pj=bb+OFF+j; long long A=0,B=0;
    for(int k=1;k<N;k++){ int p=pj[k]+pj[-k]; A+=C[k]*(long long)p; B+=(long long)p*p; }
    return -4LL*a[j]*A+4*B;
}
static inline void flipfull(int m){
    int am=a[m];
    for(int k=1;k<N;k++){ int p=bb[OFF+m+k]+bb[OFF+m-k]; C[k]+= -2LL*am*p; }
    a[m]=-am; bb[OFF+m]=-am;
}
/* tabu refinement; s[] in/out (best found written back) */
static long long refine(int *s,int maxiter,int tenure,int tjit,const char*out){
    memcpy(a,s,sizeof(int)*(N+2)); syncbb();
    long long E=computeE(); long long lb=E; memcpy(bestloc,a,sizeof(int)*(N+2));
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);}
    for(int j=1;j<=N;j++) tabu[j]=-1000000;
    for(int it=1;it<=maxiter;it++){
        iters++;
        if((iters&255)==0 && cpu()-T0>=TLIM) break;
        long long bd=LLONG_MAX; int bj=-1,cnt=0;
        for(int j=1;j<=N;j++){
            if(it-tabu[j] < tenure + (tjit?rnd(tjit):0)) continue;
            long long d=dfull(j);
            if(d<bd){bd=d;bj=j;cnt=1;} else if(d==bd){cnt++; if(rnd(cnt)==0) bj=j;}
        }
        if(bj<0) continue;
        flipfull(bj); E+=bd; tabu[bj]=it;
        if(E<lb){ lb=E; memcpy(bestloc,a,sizeof(int)*(N+2));
            if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);} }
    }
    memcpy(s,bestloc,sizeof(int)*(N+2));
    return lb;
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    TLIM=argc>2?atof(argv[2]):10.0;
    int tenure=argc>3?atoi(argv[3]):15;
    const char*out=argc>4?argv[4]:"/work/labs/best5.txt";
    int T=argc>5?atoi(argv[5]):12000;
    int mutb=argc>6?atoi(argv[6]):6;
    int tjit=argc>7?atoi(argv[7]):8;
    rs=(unsigned long long)seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=7;
    for(int i=0;i<20;i++) xr();
    T0=cpu();
    static int pool[POP][N+2]; static long long poolE[POP];
    int startp=0;
    if(argc>8){ FILE*f=fopen(argv[8],"r"); if(f){ int c,cnt=0; while((c=fgetc(f))!=EOF&&cnt<N){ if(c=='+'||c=='-') a[++cnt]= c=='+'?1:-1; } fclose(f);
        if(cnt==N){ memcpy(pool[0],a,sizeof(int)*(N+2)); memcpy(a,pool[0],sizeof(int)*(N+2)); syncbb(); poolE[0]=computeE(); if(poolE[0]<bestE){bestE=poolE[0];memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);} startp=1; } } }
    for(int p=startp;p<POP;p++){
        for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1;
        memcpy(pool[p],a,sizeof(int)*(N+2));
        poolE[p]=refine(pool[p], 4000, tenure, tjit, out);
    }
    long long children=0;
    while(cpu()-T0<TLIM){
        int i1=rnd(POP), i2=rnd(POP);
        int child[N+2];
        for(int i=1;i<=N;i++) child[i]= (xr()&1)? pool[i1][i] : pool[i2][i];
        int k=1+rnd(mutb);
        for(int t=0;t<k;t++){ int j=1+rnd(N); child[j]=-child[j]; }
        long long ce=refine(child,T,tenure,tjit,out);
        children++;
        /* replace worst if better */
        int w=0; for(int p=1;p<POP;p++) if(poolE[p]>poolE[w]) w=p;
        if(ce<poolE[w]){ memcpy(pool[w],child,sizeof(int)*(N+2)); poolE[w]=ce; }
        if((children&63)==0) printf("child %lld best=%lld\n",children,bestE),fflush(stdout);
    }
    printf("done iters=%lld children=%lld bestE=%lld\n",iters,children,bestE);
    return 0;
}

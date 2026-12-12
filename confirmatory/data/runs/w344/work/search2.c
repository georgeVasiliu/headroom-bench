#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define NP 300

static int w[N+1];
static int spf[N+1];
static int plist[NP], pidx_of[N+1], np;
static int sgn[NP];
static int f[N+1], S[N+1];
static long long W[N+1], WS[N+1];
static long long Ecur;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }
static inline double rndd(void){ return (rnd()&0xffffff)/(double)0x1000000; }

static void sieve(void){
    np=0;
    for(int i=0;i<=N;i++) spf[i]=0;
    for(int i=2;i<=N;i++){
        if(spf[i]==0){ spf[i]=i; plist[np]=i; pidx_of[i]=np; np++; }
        for(int j=0;j<np && plist[j]<=spf[i] && (long long)plist[j]*i<=N;j++) spf[plist[j]*i]=plist[j];
    }
    for(int m=1;m<=N;m++) w[m]=N/m;
}

static void build_f(void){
    f[1]=1;
    for(int i=2;i<=N;i++){ int p=spf[i]; f[i]=f[i/p]*(sgn[pidx_of[p]]?1:-1); }
}
static void rebuild(void){
    long long E=0,ws=0; int t=0;
    for(int m=1;m<=N;m++){ t+=f[m]; S[m]=t; E+=(long long)w[m]*t*t; W[m]=W[m-1]+w[m]; ws+=(long long)w[m]*t; WS[m]=ws; }
    Ecur=E;
}
static long long delta_flip(int pi){
    int p=plist[pi];
    long long acc=0; long long A=0;
    for(int a=p;a<=N;a+=p){
        int b=a+p-1; if(b>N) b=N;
        A += f[a];
        acc += A*A*(W[b]-W[a-1]) - A*(WS[b]-WS[a-1]);
    }
    return 4*acc;
}
static void apply_flip(int pi){
    int p=plist[pi];
    for(int i=p;i<=N;i+=p) f[i]=-f[i];
    sgn[pi]^=1;
    rebuild();
}

static long long bestE;
static int bestsgn[NP];
static void save_best(const char*path){
    FILE*fp=fopen(path,"w");
    for(int i=1;i<=N;i++) fputc(f[i]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
}
static void try_record(void){
    if(Ecur<bestE){
        bestE=Ecur; memcpy(bestsgn,sgn,sizeof(int)*np);
        save_best("/work/best_mult.txt");
        printf("E=%lld\n",bestE); fflush(stdout);
    }
}

/* ---------- full sequence search ---------- */
static int X[N+1];
static long long fullE(void){
    long long E=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i]; E+=(long long)t*t; } }
    return E;
}
/* tables: for each d, Ss[d][m], suffix sums T[d][m] */
static int Ss[N+1][N+1];
static long long T[N+1][N+1];
static int nd[N+1];
static long long Ef;
static void build_full(void){
    long long E=0;
    for(int d=1;d<=N;d++){
        int t=0,n=N/d; nd[d]=n;
        for(int m=1;m<=n;m++){ t+=X[m*d]; Ss[d][m]=t; E+=(long long)t*t; }
        long long s=0;
        for(int m=n;m>=1;m--){ s+=Ss[d][m]; T[d][m]=s; }
    }
    Ef=E;
}
static long long delta_x(int j){
    long long acc=0;
    for(int d=1;d<=N;d++){
        if(j%d) continue;
        int k=j/d;
        acc += -4LL*X[j]*T[d][k] + 4LL*(nd[d]-k+1);
    }
    return acc;
}
static long long bestFull=1LL<<62;
static void save_full(void){
    FILE*fp=fopen("/work/best_full.txt","w");
    for(int i=1;i<=N;i++) fputc(X[i]>0?'+':'-',fp);
    fputc('\n',fp); fclose(fp);
}

int main(int argc,char**argv){
    sieve();
    const char*mode = argc>1?argv[1]:"mult";
    double tlimit = argc>2?atof(argv[2]):5.0;
    rs ^= (unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL;
    for(int i=0;i<64;i++) rnd();
    clock_t t0=clock();
#define ELAPSED ((double)(clock()-t0)/CLOCKS_PER_SEC)

    if(!strcmp(mode,"mult")){
        bestE=1LL<<62; int bs2[NP]; long long bE=bestE;
        long long restarts=0;
        while(ELAPSED<tlimit){
            restarts++;
            for(int i=0;i<np;i++) sgn[i]= rnd()&1;
            build_f(); rebuild();
            for(;;){
                long long bd=0; int bi=-1;
                for(int i=0;i<np;i++){ long long d=delta_flip(i); if(d<bd){ bd=d; bi=i; } }
                if(bi<0) break;
                apply_flip(bi);
            }
            try_record();
        }
        printf("done restarts=%lld bestE=%lld\n",restarts,bestE);
    }
    else if(!strcmp(mode,"anneal")){
        bestE=1LL<<62;
        /* init random then greedy */
        for(int i=0;i<np;i++) sgn[i]= rnd()&1;
        build_f(); rebuild();
        for(;;){ long long bd=0; int bi=-1; for(int i=0;i<np;i++){ long long d=delta_flip(i); if(d<bd){bd=d;bi=i;} } if(bi<0) break; apply_flip(bi); }
        try_record();
        double T=200.0; int it=0;
        while(ELAPSED<tlimit){
            it++;
            /* pick random prime */
            int i=rnd()%np;
            long long d=delta_flip(i);
            if(d<=0 || rndd()<exp(-(double)d/T)) apply_flip(i);
            try_record();
            if((it&1023)==0){ T*=0.999; if(T<0.05) T=0.05; }
        }
        printf("done it=%d bestE=%lld\n",it,bestE);
    }
    else if(!strcmp(mode,"full")){
        /* read start from file argv[4] */
        const char*start = argc>4?argv[4]:"/work/best_mult.txt";
        FILE*fp=fopen(start,"r"); if(!fp){printf("no start\n");return 1;}
        int c,j=0; while((c=fgetc(fp))!=EOF && j<N){ if(c=='+'){X[++j]=1;} else if(c=='-'){X[++j]=-1;} }
        fclose(fp);
        build_full();
        bestFull=Ef; save_full();
        printf("start Ef=%lld\n",Ef); fflush(stdout);
        long long steps=0;
        while(ELAPSED<tlimit){
            /* greedy pass */
            int improved=0;
            for(;;){
                long long bd=0; int bj=-1;
                for(int jj=1;jj<=N;jj++){ long long d=delta_x(jj); if(d<bd){bd=d;bj=jj;} }
                if(bj<0) break;
                X[bj]=-X[bj]; build_full(); steps++; improved=1;
                if(Ef<bestFull){ bestFull=Ef; save_full(); printf("full E=%lld steps=%lld\n",Ef,steps); fflush(stdout); }
                if(ELAPSED>tlimit) break;
            }
            if(!improved || ELAPSED>tlimit){
                /* perturb: random flips */
                int k=1+rnd()%4;
                for(int z=0;z<k;z++){ int jj=1+rnd()%N; X[jj]=-X[jj]; }
                build_full();
            }
        }
        printf("done full bestE=%lld\n",bestFull);
    }
    return 0;
}

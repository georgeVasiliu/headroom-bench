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
static long long Ecur;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>16); }

static void sieve(void){
    for(int i=0;i<=N;i++) spf[i]=0;
    np=0;
    for(int i=2;i<=N;i++){
        if(spf[i]==0){ spf[i]=i; plist[np]=i; pidx_of[i]=np; np++; }
        for(int j=0;j<np && plist[j]<=spf[i] && (long long)plist[j]*i<=N;j++) spf[plist[j]*i]=plist[j];
    }
    for(int m=1;m<=N;m++) w[m]=N/m;
}

static void build_f(void){
    f[1]=1;
    for(int i=2;i<=N;i++){
        int p=spf[i];
        f[i]=f[i/p]*(sgn[pidx_of[p]]?1:-1);
    }
}
static long long compute_E(void){
    long long E=0; int t=0;
    for(int m=1;m<=N;m++){ t+=f[m]; S[m]=t; E+=(long long)w[m]*t*t; }
    return E;
}

/* delta if we flip sign of prime p (index pi) */
static long long delta_flip(int pi){
    int p=plist[pi];
    long long acc=0; int A=0;
    for(int m=1;m<=N;m++){
        if(m%p==0) A+=f[m];
        acc += (long long)w[m]*((long long)A*A - (long long)S[m]*A);
    }
    return 4*acc;
}
static void apply_flip(int pi){
    int p=plist[pi];
    for(int i=p;i<=N;i+=p) f[i]=-f[i];
    sgn[pi]^=1;
    Ecur=compute_E();
}

/* full sequence energy */
static int X[N+1];
static long long fullE(void){
    long long E=0;
    for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){ t+=X[i]; E+=(long long)t*t; } }
    return E;
}

int main(int argc,char**argv){
    sieve();
    const char*mode = argc>1?argv[1]:"mult";
    long long iters = argc>2?atoll(argv[2]):1000000;
    rs ^= (unsigned long long)(argc>3?atoll(argv[3]):12345)*2654435761ULL;
    for(int i=0;i<64;i++) rnd();

    if(!strcmp(mode,"mult")){
        long long bestE = (long long)1<<62;
        int bestsgn[NP]; int bestf[N+1];
        clock_t t0=clock();
        long long restarts=0;
        while(1){
            if((restarts & 63)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC > (double)iters) break; }
            restarts++;
            for(int i=0;i<np;i++) sgn[i]= rnd()&1;
            build_f(); Ecur=compute_E();
            /* greedy descent */
            for(;;){
                long long bd=0; int bi=-1;
                for(int i=0;i<np;i++){ long long d=delta_flip(i); if(d<bd){ bd=d; bi=i; } }
                if(bi<0) break;
                apply_flip(bi);
            }
            if(Ecur<bestE){
                bestE=Ecur; memcpy(bestsgn,sgn,sizeof(int)*np); memcpy(bestf,f,sizeof(int)*(N+1));
                printf("mult bestE=%lld restart=%lld\n",bestE,restarts); fflush(stdout);
                FILE*fp=fopen("/work/best_mult.txt","w");
                for(int i=1;i<=N;i++) fputc(bestf[i]>0?'+':'-',fp);
                fputc('\n',fp); fclose(fp);
                fp=fopen("/work/best_mult_E.txt","w"); fprintf(fp,"%lld\n",bestE); fclose(fp);
            }
        }
        printf("done restarts=%lld bestE=%lld\n",restarts,bestE);
    }
    return 0;
}

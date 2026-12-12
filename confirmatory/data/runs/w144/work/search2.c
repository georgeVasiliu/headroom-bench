#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 178
#define OFF N
static int a[N];
static int aa[3*N+2];
static int C[N];
static long long E;
static unsigned long long rngstate;

static inline unsigned long long rnd64(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rndint(int m){ return (int)(rnd64() % (unsigned long long)m); }
static inline double rndd(void){ return (double)(rnd64()>>11) * (1.0/9007199254740992.0); }

static void set_a(int i,int v){ a[i]=v; aa[OFF+i]=v; }

static long long computeE(void){
    long long e=0;
    for(int k=1;k<N;k++){
        int c=0;
        for(int i=0;i+k<N;i++) c+=a[i]*a[i+k];
        C[k]=c; e+=(long long)c*c;
    }
    return e;
}

static inline int deltaE(int i){
    const int ai=a[i];
    const int *p=aa+OFF+i;
    int de=0;
    for(int k=1;k<N;k++){
        int s=p[-k]+p[k];
        int d=-2*ai*s;
        int c=C[k];
        de+=2*c*d+d*d;
    }
    return de;
}

static void doflip(int i){
    const int ai=a[i];
    const int *p=aa+OFF+i;
    for(int k=1;k<N;k++){
        int s=p[-k]+p[k];
        int d=-2*ai*s;
        E += 2*(long long)C[k]*d + (long long)d*d;
        C[k]+=d;
    }
    set_a(i,-ai);
}

static int bestseq[N];
static long long bestE;
static double tlimit,t0;

static double now(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void savebest(void){
    FILE *f=fopen("best.txt","w");
    for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static void record(void){
    if(E<bestE){ bestE=E; memcpy(bestseq,a,sizeof(a)); savebest();
        fprintf(stderr,"E=%lld t=%.1f\n",bestE,now()-t0); }
}

static void randominit(void){
    for(int i=0;i<N;i++) set_a(i,(rnd64()&1)?1:-1);
    E=computeE();
}

static void loadcur(void){
    for(int i=0;i<N;i++) aa[OFF+i]=a[i];
    E=computeE();
}

static void perturb(int k){
    for(int j=0;j<k;j++){ int i=rndint(N); doflip(i); }
}

/* tabu search for `steps` iterations; returns best E seen in this run (cur = final) */
static long long ts_run(long long steps,int tb,int tr,int *tabu,long long iter0){
    long long lbest=E;
    for(long long t=0;t<steps;t++){
        long long iter=iter0+t;
        int bi=-1,bde=0x7fffffff,cnt=0;
        for(int i=0;i<N;i++){
            int de=deltaE(i);
            if(iter<tabu[i] && E+de>=bestE) continue;
            if(de<bde){ bde=de; bi=i; cnt=1; }
            else if(de==bde){ cnt++; if(rndint(cnt)==0) bi=i; }
        }
        if(bi<0) break;
        doflip(bi);
        tabu[bi]=iter+tb+rndint(tr+1);
        if(E<lbest) lbest=E;
        if(E<bestE) record();
    }
    return lbest;
}

int main(int argc,char**argv){
    rngstate = argc>1 ? strtoull(argv[1],0,10) : 88172645463325252ULL;
    tlimit = argc>2 ? atof(argv[2]) : 5.0;
    int tb = argc>3 ? atoi(argv[3]) : 20;
    int tr = argc>4 ? atoi(argv[4]) : 10;
    long long stag = argc>5 ? atoll(argv[5]) : 50000;
    int pertk = argc>6 ? atoi(argv[6]) : 5;
    int restartmode = argc>7 ? atoi(argv[7]) : 1;
    if(rngstate==0) rngstate=12345;
    bestE = 1LL<<60;
    FILE *fb=fopen("best.txt","r");
    if(fb){ char s[512]; if(fscanf(fb,"%511s",s)==1 && (int)strlen(s)==N){
        for(int i=0;i<N;i++) a[i]= s[i]=='+'?1:-1;
        for(int i=0;i<N;i++) aa[OFF+i]=a[i];
        E=computeE(); bestE=E; memcpy(bestseq,a,sizeof(a));
        fprintf(stderr,"loaded best E=%lld\n",bestE);
    } fclose(fb);}
    t0=now();
    int tabu[N];
    long long iter=0, restarts=0;
    int first=1;
    while(now()-t0<tlimit){
        if(first){ randominit(); first=0; }
        else if(restartmode==0) randominit();
        else { memcpy(a,bestseq,sizeof(a)); loadcur(); perturb(pertk); }
        restarts++;
        for(int i=0;i<N;i++) tabu[i]=-1;
        long long lastImp=iter;
        while(iter-lastImp<stag){
            if((iter&1023)==0 && now()-t0>=tlimit) break;
            iter++;
            int bi=-1,bde=0x7fffffff,cnt=0;
            for(int i=0;i<N;i++){
                int de=deltaE(i);
                if(iter<tabu[i] && E+de>=bestE) continue;
                if(de<bde){ bde=de; bi=i; cnt=1; }
                else if(de==bde){ cnt++; if(rndint(cnt)==0) bi=i; }
            }
            if(bi<0) break;
            doflip(bi);
            tabu[bi]=iter+tb+rndint(tr+1);
            if(E<bestE){ record(); lastImp=iter; }
        }
    }
    fprintf(stderr,"final bestE=%lld iters=%lld restarts=%lld\n",bestE,iter,restarts);
    printf("%lld\n",bestE);
    return 0;
}

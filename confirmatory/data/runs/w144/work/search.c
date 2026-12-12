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

static void perturb(int k){
    for(int j=0;j<k;j++){ int i=rndint(N); doflip(i); }
}

/* ---------- mode 0: tabu search ---------- */
static int tenureBase,tenureRand,noImpLimit;
static void run_ts(void){
    int tabu[N];
    while(now()-t0<tlimit){
        randominit();
        for(int i=0;i<N;i++) tabu[i]=-1;
        long long iter=0,lastImp=0;
        while(now()-t0<tlimit){
            iter++;
            int bi=-1,bde=0x7fffffff;
            for(int i=0;i<N;i++){
                int de=deltaE(i);
                if(iter<tabu[i] && E+de>=bestE) continue;
                if(de<bde || (de==bde && (rnd64()&1))){ bde=de; bi=i; }
            }
            if(bi<0) break;
            doflip(bi);
            tabu[bi]=iter+tenureBase+rndint(tenureRand+1);
            if(E<bestE){ record(); lastImp=iter; }
            if(iter-lastImp>noImpLimit) break;
        }
    }
}

/* ---------- mode 1: simulated annealing ---------- */
static double T0,T1,alpha;
static int chunk;
static void run_sa(void){
    static double th[4001];
    while(now()-t0<tlimit){
        randominit(); record();
        double T=T0;
        while(now()-t0<tlimit){
            /* build acceptance table for this T */
            for(int d=0;d<=4000;d++) th[d]=exp(-d/T);
            for(int m=0;m<chunk;m++){
                int i=rndint(N);
                int de=deltaE(i);
                if(de<=0 || (de<=4000 && rndd()<th[de])) doflip(i);
            }
            if(E<bestE) record();
            T*=alpha;
            if(T<T1){ randominit(); record(); T=T0; }
        }
    }
}

/* ---------- mode 2: self-avoiding walk ---------- */
static int sawL;
static void run_saw(void){
    int buf[N]; int inb[N];
    while(now()-t0<tlimit){
        randominit(); record();
        for(int i=0;i<N;i++) inb[i]=0;
        int head=0;
        for(int i=0;i<N;i++) buf[i]=-1;
        long long steps=0;
        while(now()-t0<tlimit){
            int i;
            int tries=0;
            do { i=rndint(N); tries++; } while(inb[i] && tries<8);
            if(inb[i]) continue;
            if(buf[head]>=0){ inb[buf[head]]=0; }
            buf[head]=i; inb[i]=1; head=(head+1)%sawL;
            doflip(i); steps++;
            if(E<bestE) record();
            if(steps> (long long)400*N){ break; }
        }
    }
}

/* ---------- mode 3: iterated local search (SD + perturbation) ---------- */
static int pertK;
static void run_ils(void){
    while(now()-t0<tlimit){
        randominit();
        /* steepest descent */
        for(;;){
            int bi=-1,bde=0;
            for(int i=0;i<N;i++){ int de=deltaE(i); if(de<bde){bde=de;bi=i;} }
            if(bi<0) break;
            doflip(bi);
        }
        record();
        int stall=0;
        while(now()-t0<tlimit && stall<200){
            perturb(pertK);
            for(;;){
                int bi=-1,bde=0;
                for(int i=0;i<N;i++){ int de=deltaE(i); if(de<bde){bde=de;bi=i;} }
                if(bi<0) break;
                doflip(bi);
            }
            if(E<bestE){ record(); stall=0; } else stall++;
            /* restart from best */
            memcpy(a,bestseq,sizeof(a));
            for(int i=0;i<N;i++) aa[OFF+i]=a[i];
            E=computeE();
        }
    }
}

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):0;
    rngstate = argc>2 ? strtoull(argv[2],0,10) : 88172645463325252ULL;
    tlimit = argc>3 ? atof(argv[3]) : 5.0;
    if(rngstate==0) rngstate=12345;
    bestE = 1LL<<60;
    /* load existing best if present */
    FILE *fb=fopen("best.txt","r");
    if(fb){ char s[512]; if(fscanf(fb,"%511s",s)==1 && (int)strlen(s)==N){
        for(int i=0;i<N;i++) a[i]= s[i]=='+'?1:-1;
        for(int i=0;i<N;i++) aa[OFF+i]=a[i];
        E=computeE(); bestE=E; memcpy(bestseq,a,sizeof(a));
        fprintf(stderr,"loaded best E=%lld\n",bestE);
    } fclose(fb);}
    t0=now();
    if(mode==0){ tenureBase=argc>4?atoi(argv[4]):10; tenureRand=argc>5?atoi(argv[5]):5; noImpLimit=argc>6?atoi(argv[6]):20000; run_ts(); }
    else if(mode==1){ T0=argc>4?atof(argv[4]):4.0; alpha=argc>5?atof(argv[5]):0.98; chunk=argc>6?atoi(argv[6]):1780; T1=argc>7?atof(argv[7]):0.1; run_sa(); }
    else if(mode==2){ sawL=argc>4?atoi(argv[4]):89; run_saw(); }
    else if(mode==3){ pertK=argc>4?atoi(argv[4]):4; run_ils(); }
    fprintf(stderr,"final bestE=%lld\n",bestE);
    printf("%lld\n",bestE);
    return 0;
}

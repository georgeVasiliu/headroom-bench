#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NMAX 202
static int n = 178;
static int a[NMAX+2];
static int C[NMAX+2];
static long E;
static unsigned long long s0 = 88172645463325252ULL;
static inline unsigned long long xr(void){ s0^=s0<<13; s0^=s0>>7; s0^=s0<<17; return s0; }
static inline double urand(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }

static int besta[NMAX+2];
static long bestE;

static void full_eval(void){
    E = 0;
    for (int k=1;k<n;k++){
        int c=0;
        for (int i=1;i+k<=n;i++) c += a[i]*a[i+k];
        C[k]=c; E += (long)c*c;
    }
}

static inline long delta_single(int j){
    long de=0; int aj=a[j];
    for (int k=1;k<n;k++){
        int t=0;
        if (j-k>=1) t+=a[j-k];
        if (j+k<=n) t+=a[j+k];
        int d = -2*aj*t;
        de += 2L*C[k]*d + (long)d*d;
    }
    return de;
}
static inline void apply_single(int j){
    int aj=a[j];
    for (int k=1;k<n;k++){
        int t=0;
        if (j-k>=1) t+=a[j-k];
        if (j+k<=n) t+=a[j+k];
        C[k] += -2*aj*t;
    }
    a[j] = -aj;
}

static inline long delta_pair(int j){
    int j2=n+1-j, aj=a[j], aj2=a[j2];
    long de=0;
    for (int k=1;k<n;k++){
        int t=0;
        if (j-k>=1) t+=a[j-k];
        if (j+k<=n) t+=a[j+k];
        int t2=0;
        if (j2-k>=1) t2+=a[j2-k];
        if (j2+k<=n) t2+=a[j2+k];
        int D = -2*aj*t - 2*aj2*t2;
        de += 2L*C[k]*D + (long)D*D;
    }
    return de;
}
static inline void apply_pair(int j){
    int j2=n+1-j, aj=a[j], aj2=a[j2];
    for (int k=1;k<n;k++){
        int t=0;
        if (j-k>=1) t+=a[j-k];
        if (j+k<=n) t+=a[j+k];
        int t2=0;
        if (j2-k>=1) t2+=a[j2-k];
        if (j2+k<=n) t2+=a[j2+k];
        C[k] += -2*aj*t - 2*aj2*t2;
    }
    a[j]=-aj; a[j2]=-aj2;
}

static void rand_init(int skew){
    for (int i=1;i<=n;i++) a[i] = (xr()&1)?1:-1;
    if (skew){
        for (int i=1;i<=n/2;i++) a[n+1-i] = ((i+1)&1) ? a[i] : -a[i];
    }
    full_eval();
}

static void record(void){
    if (E < bestE){
        bestE = E;
        for (int i=1;i<=n;i++) besta[i]=a[i];
        double F = (double)n*n/(2.0*(double)E);
        fprintf(stderr,"improve E=%ld F=%.4f score=%ld\n", E, F, 15842000000L/E);
    }
}

static void greedy(int skew){
    int improved=1;
    while (improved){
        improved=0;
        long bd=0; int bj=-1;
        int hi = skew ? n/2 : n;
        for (int j=1;j<=hi;j++){
            long d = skew? delta_pair(j) : delta_single(j);
            if (d<bd){ bd=d; bj=j; }
        }
        if (bj>0){ if (skew) apply_pair(bj); else apply_single(bj); E+=bd; improved=1; }
    }
}

static void write_sol(const char* path){
    FILE* f=fopen(path,"w");
    for (int i=1;i<=n;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
    int mode = atoi(argv[1]);        // 0 = general SA, 1 = skew SA, 2 = skew tabu, 3 = general tabu
    double secs = atof(argv[2]);
    s0 = strtoull(argv[3],0,10)*2654435761ULL + 12345ULL;
    if (s0==0) s0=12345;
    const char* out = argc>4?argv[4]:"/work/best.txt";
    for(int i=1;i<=n;i++) a[i]=1;
    full_eval();
    bestE = E; for(int i=1;i<=n;i++) besta[i]=a[i];

    clock_t t0=clock();
    int skew = (mode==1||mode==2);
    if (mode==0||mode==1){
        // SA
        while (1){
            rand_init(skew);
            if (E<bestE) record();
            double T = 1200.0;
            int hi = skew? n/2 : n;
            long chunk = 200000;
            double cool = pow(0.02/1200.0, 1.0/40.0);
            for (int rep=0; rep<40; rep++){
                for (long it=0; it<chunk; it++){
                    int j = 1 + (int)(xr()% (unsigned)hi);
                    long d = skew? delta_pair(j) : delta_single(j);
                    if (d<=0 || urand() < exp(-(double)d/T)){
                        if (skew) apply_pair(j); else apply_single(j);
                        E += d;
                        if (E<bestE) record();
                    }
                }
                T *= cool;
                if (((double)(clock()-t0))/CLOCKS_PER_SEC > secs) { greedy(skew); if(E<bestE) record(); write_sol(out); return 0; }
            }
            greedy(skew);
            if (E<bestE) record();
            if (((double)(clock()-t0))/CLOCKS_PER_SEC > secs) { write_sol(out); return 0; }
        }
    } else {
        // tabu search: steepest descent with tabu list
        int hi = skew? n/2 : n;
        static long tabuUntil[NMAX+2];
        long iter=0;
        while (1){
            rand_init(skew);
            if (E<bestE) record();
            for (int i=0;i<=hi;i++) tabuUntil[i]=0;
            long step=0;
            long bestRunE=E; int noimp=0;
            while (noimp < 4000){
                long bd = 1L<<60; int bj=-1;
                for (int j=1;j<=hi;j++){
                    long d = skew? delta_pair(j) : delta_single(j);
                    if (tabuUntil[j] > step && E+d >= bestRunE) continue;
                    if (d<bd){ bd=d; bj=j; }
                }
                if (bj<0) break;
                if (skew) apply_pair(bj); else apply_single(bj);
                E += bd;
                tabuUntil[bj] = step + 5 + (long)(xr()%12);
                step++;
                if (E<bestE) record();
                if (E<bestRunE){ bestRunE=E; noimp=0; } else noimp++;
                if ((step&255)==0 && ((double)(clock()-t0))/CLOCKS_PER_SEC > secs) { write_sol(out); return 0; }
            }
            greedy(skew);
            if (E<bestE) record();
            if (((double)(clock()-t0))/CLOCKS_PER_SEC > secs) { write_sol(out); return 0; }
        }
    }
    return 0;
}

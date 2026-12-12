#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NMAX 202
static int n = 178;
static int a[NMAX+4];
static int C[NMAX+4];
static long E;
static unsigned long long s0 = 88172645463325252ULL;
static inline unsigned long long xr(void){ s0^=s0<<13; s0^=s0>>7; s0^=s0<<17; return s0; }
static inline double urand(void){ return (double)(xr()>>11) * (1.0/9007199254740992.0); }

static int besta[NMAX+4];
static long bestE;
static const char* outpath;
static clock_t t0;
static double secs;

static double elapsed(void){ return ((double)(clock()-t0))/CLOCKS_PER_SEC; }

static void full_eval(void){
    E = 0;
    for (int k=1;k<n;k++){
        int c=0;
        for (int i=1;i+k<=n;i++) c += a[i]*a[i+k];
        C[k]=c; E += (long)c*c;
    }
}

static inline int delta_single(int j){
    int de=0, aj=a[j];
    int lim = (j-1 < n-j)? j-1 : n-j;
    for (int k=1;k<=lim;k++){
        int d=-2*aj*(a[j-k]+a[j+k]);
        de += 2*C[k]*d + d*d;
    }
    if (j-1>lim){ for (int k=lim+1;k<=j-1;k++){ int d=-2*aj*a[j-k]; de += 2*C[k]*d + d*d; } }
    else if (n-j>lim){ for (int k=lim+1;k<=n-j;k++){ int d=-2*aj*a[j+k]; de += 2*C[k]*d + d*d; } }
    return de;
}
static inline void apply_single(int j){
    int aj=a[j];
    int lim = (j-1 < n-j)? j-1 : n-j;
    for (int k=1;k<=lim;k++) C[k] += -2*aj*(a[j-k]+a[j+k]);
    if (j-1>lim){ for (int k=lim+1;k<=j-1;k++) C[k] += -2*aj*a[j-k]; }
    else if (n-j>lim){ for (int k=lim+1;k<=n-j;k++) C[k] += -2*aj*a[j+k]; }
    a[j]=-aj;
}

/* simultaneous flip of j and j2=n+1-j (used for skew-symmetric search) */
static inline int delta_pair(int j){
    int j2=n+1-j, aj=a[j], aj2=a[j2];
    int de=0;
    int k0 = j2>j ? j2-j : j-j2;
    for (int k=1;k<n;k++){
        int t=0,t2=0;
        if (j-k>=1) t+=a[j-k];
        if (j+k<=n) t+=a[j+k];
        if (j2-k>=1) t2+=a[j2-k];
        if (j2+k<=n) t2+=a[j2+k];
        int D = -2*aj*t - 2*aj2*t2;
        if (k==k0) D += 4*aj*aj2;
        de += 2*C[k]*D + D*D;
    }
    return de;
}
static inline void apply_pair(int j){
    int j2=n+1-j, aj=a[j], aj2=a[j2];
    int k0 = j2>j ? j2-j : j-j2;
    for (int k=1;k<n;k++){
        int t=0,t2=0;
        if (j-k>=1) t+=a[j-k];
        if (j+k<=n) t+=a[j+k];
        if (j2-k>=1) t2+=a[j2-k];
        if (j2+k<=n) t2+=a[j2+k];
        int D = -2*aj*t - 2*aj2*t2;
        if (k==k0) D += 4*aj*aj2;
        C[k]+=D;
    }
    a[j]=-aj; a[j2]=-aj2;
}

static void rand_init(int skew){
    for (int i=1;i<=n;i++) a[i] = (xr()&1)?1:-1;
    if (skew) for (int i=1;i<=n/2;i++) a[n+1-i] = ((i+1)&1) ? a[i] : -a[i];
    full_eval();
}

static void record(void){
    if (E < bestE){
        bestE = E;
        for (int i=1;i<=n;i++) besta[i]=a[i];
        fprintf(stderr,"improve E=%ld F=%.4f score=%ld t=%.1f\n", E, (double)n*n/(2.0*(double)E), 15842000000L/E, elapsed());
        fflush(stderr);
    }
}
static void write_sol(void){
    FILE* f=fopen(outpath,"w");
    if(!f) return;
    for (int i=1;i<=n;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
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

/* load sequence from file (first n symbols) */
static int load(const char* p){
    FILE* f=fopen(p,"r"); if(!f) return 0;
    int i=1,c;
    while ((c=fgetc(f))!=EOF && i<=n){ if(c=='+'){a[i++]=1;} else if(c=='-'){a[i++]=-1;} }
    fclose(f);
    if(i<=n) return 0;
    full_eval(); return 1;
}

int main(int argc,char**argv){
    int mode = atoi(argv[1]);
    secs = atof(argv[2]);
    s0 = strtoull(argv[3],0,10)*2654435761ULL + 987654321ULL;
    if (s0==0) s0=12345;
    outpath = argc>4?argv[4]:"/work/best.txt";
    double p1 = argc>5?atof(argv[5]):1200.0;   /* T0 or tenure */
    double p2 = argc>6?atof(argv[6]):0.02;     /* Tmin or noimp */
    int skew = (mode==1||mode==2||mode==5);
    t0=clock();


    if (mode==8){
        for (int trial=0; trial<300; trial++){
            rand_init(1); long E0=E;
            int j=1+(int)(xr()%(unsigned)(n/2));
            int d=delta_pair(j); apply_pair(j);
            long Et=0; for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k]; Et+=(long)c*c;}
            if (Et != E0+d){ printf("FAIL pair j=%d E0=%ld d=%d pred=%ld true=%ld\n",j,E0,d,E0+d,Et); return 1;}
            for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k]; if(c!=C[k]){printf("FAIL Cpair k=%d\n",k); return 1;}}
        }
        printf("pair OK\n");
        for (int trial=0; trial<300; trial++){
            rand_init(0); long E0=E;
            int j=1+(int)(xr()%(unsigned)n);
            int d=delta_single(j); apply_single(j);
            long Et=0; for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k]; Et+=(long)c*c;}
            if (Et != E0+d){ printf("FAIL single j=%d E0=%ld d=%d pred=%ld true=%ld\n",j,E0,d,E0+d,Et); return 1;}
            for(int k=1;k<n;k++){int c=0;for(int i=1;i+k<=n;i++)c+=a[i]*a[i+k]; if(c!=C[k]){printf("FAIL Csingle k=%d\n",k); return 1;}}
        }
        printf("single OK\n");
        return 0;
    }
    int started=0;
    if (argc>7){ started = load(argv[7]); }
    if (!started){ for(int i=1;i<=n;i++) a[i]=1; full_eval(); }
    bestE = E; for(int i=1;i<=n;i++) besta[i]=a[i];
    record();
    int hi = skew? n/2 : n;

    if (mode==0||mode==1){
        /* SA with restarts: after each cooling cycle, restart from best with perturbation */
        double T0=p1, Tmin=p2;
        long chunk = 100000; int reps=30;
        double cool = pow(Tmin/T0, 1.0/reps);
        while (1){
            if (elapsed()>secs) break;
            if (xr()%4==0) rand_init(skew);
            else { /* perturb best */
                for(int i=1;i<=n;i++) a[i]=besta[i];
                for(int t=0;t<8;t++){ int j=1+(int)(xr()%(unsigned)hi); if(skew) apply_pair(j); else apply_single(j); }
                full_eval();
            }
            if (E<bestE) record();
            double T=T0;
            for (int rep=0; rep<reps; rep++){
                for (long it=0; it<chunk; it++){
                    int j = 1 + (int)(xr()%(unsigned)hi);
                    int d = skew? delta_pair(j) : delta_single(j);
                    if (d<=0 || urand() < exp(-(double)d/T)){
                        if (skew) apply_pair(j); else apply_single(j);
                        E += d;
                        if (E<bestE) record();
                    }
                }
                T *= cool;
                if (elapsed()>secs) break;
            }
            greedy(skew); record(); write_sol();
        }
    } else if (mode==2||mode==3){
        int tenure = (int)p1; long noimpLim = (long)p2;
        if (noimpLim<=0) noimpLim=5000;
        static long tabuUntil[NMAX+4];
        while (1){
            if (elapsed()>secs) break;
            if (xr()%2==0 || bestE==0) rand_init(skew);
            else { for(int i=1;i<=n;i++) a[i]=besta[i];
                   for(int t=0;t<6;t++){ int j=1+(int)(xr()%(unsigned)hi); if(skew) apply_pair(j); else apply_single(j);} full_eval(); }
            if (E<bestE) record();
            for (int i=0;i<=hi;i++) tabuUntil[i]=0;
            long step=0, runbest=E; int noimp=0;
            while (noimp<noimpLim){
                long bd = 1L<<60; int bj=-1;
                for (int j=1;j<=hi;j++){
                    long d = skew? delta_pair(j) : delta_single(j);
                    if (tabuUntil[j]>step && E+d>=runbest) continue;
                    if (d<bd){ bd=d; bj=j; }
                }
                if (bj<0) break;
                if (skew) apply_pair(bj); else apply_single(bj);
                E += bd;
                tabuUntil[bj]=step + tenure + (long)(xr()%10);
                step++;
                if (E<bestE) record();
                if (E<runbest){ runbest=E; noimp=0; } else noimp++;
                if ((step&127)==0 && elapsed()>secs) break;
            }
            greedy(skew); record(); write_sol();
        }
    } else if (mode==4||mode==5){
        /* ILS: greedy descent, perturb p1 bits, descend, accept if not worse */
        int pert = (int)p1; if(pert<1) pert=4;
        int curE;
        while (1){
            if (elapsed()>secs) break;
            rand_init(skew);
            greedy(skew); curE=(int)E; record();
            int fail=0;
            while (fail< (int)p2 && elapsed()<secs){
                for(int t=0;t<pert;t++){ int j=1+(int)(xr()%(unsigned)hi); if(skew) apply_pair(j); else apply_single(j);} 
                full_eval();
                greedy(skew);
                if (E<=curE){ curE=(int)E; fail=0; } else { fail++; }
                if (E<bestE) record();
            }
            write_sol();
        }
    }
    greedy(skew); record(); write_sol();
    return 0;
}

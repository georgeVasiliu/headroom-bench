#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 178

static int a[N], C[N];
static long long E;
static int gbest[N];
static long long gbestE = (1LL<<62);
static const char *outpath = "/work/best.txt";

static uint64_t rs = 88172645463325252ULL;
static inline uint64_t rnd64(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64() % (uint64_t)n); }

static double now_s(void){
    struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void compute_all(void){
    for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; C[k]=s; }
    E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}

static inline long long calc_dE(int j){
    long long d=0; int aj=a[j];
    for(int k=1;k<N;k++){
        int s=0; int hi=j+k, lo=j-k;
        if(hi<N) s+=a[hi];
        if(lo>=0) s+=a[lo];
        int dc=-2*aj*s;
        d += 2LL*C[k]*dc + (long long)dc*dc;
    }
    return d;
}

static inline void do_flip(int j){
    int aj=a[j]; a[j]=-aj;
    for(int k=1;k<N;k++){
        int s=0; int hi=j+k, lo=j-k;
        if(hi<N) s+=a[hi];
        if(lo>=0) s+=a[lo];
        C[k] += -2*aj*s;
    }
}

static void record(void){
    if(E<gbestE){
        gbestE=E; memcpy(gbest,a,sizeof(a));
        FILE *f=fopen(outpath,"w");
        if(f){ for(int i=0;i<N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);}        
    }
}

/* steepest descent on single flips; returns number of steps */
static int descend(void){
    int steps=0;
    for(;;){
        int bj=-1; long long bd=0;
        for(int j=0;j<N;j++){ long long d=calc_dE(j); if(d<bd){bd=d;bj=j;} }
        if(bj<0) break;
        do_flip(bj); E+=bd; steps++;
        if(E<gbestE) record();
    }
    return steps;
}

/* 2-flip descent: try all pairs once, take best improvement, repeat */
static int descend2(int maxpairs){
    int improved=0;
    for(;;){
        int bi=-1,bj=-1; long long bd=0;
        for(int i=0;i<N;i++){
            if(i>=maxpairs) break;
            for(int j=i+1;j<N;j++){
                long long d1=calc_dE(i); do_flip(i); long long d2=calc_dE(j);
                long long tot=d1+d2;
                do_flip(i); /* undo */
                if(tot<bd){bd=tot;bi=i;bj=j;}
            }
        }
        if(bi<0) break;
        long long d1=calc_dE(bi); do_flip(bi); E+=d1;
        long long d2=calc_dE(bj); do_flip(bj); E+=d2;
        improved++;
        if(E<gbestE) record();
    }
    return improved;
}

static void random_seq(void){
    for(int i=0;i<N;i++) a[i] = (rnd64()&1)?1:-1;
    compute_all();
}

/* Legendre symbol sequence length p=179, rotation r, first N terms */
static int legendre(int p, int r){
    /* chi(i) for i=0..p-1 ; seq s_i = chi((i+r) mod p), chi(0)=1 convention */
    int chi[256];
    for(int i=0;i<p;i++) chi[i]=1;
    for(int x=1;x<p;x++) chi[(long long)x*x%p]=1;
    /* mark non-residues -1 */
    int isq[256]; memset(isq,0,sizeof(isq));
    for(int x=1;x<p;x++) isq[(long long)x*x%p]=1;
    for(int i=1;i<p;i++) chi[i]= isq[i]?1:-1;
    chi[0]=1;
    for(int i=0;i<N;i++) a[i]=chi[(i+r)%p];
    compute_all();
    return 0;
}

static void perturb(int q){
    for(int t=0;t<q;t++){
        int j=rndi(N);
        long long d=calc_dE(j); do_flip(j); E+=d;
    }
}

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):0;
    double tlimit = argc>2?atof(argv[2]):10.0;
    if(argc>3) rs = strtoull(argv[3],0,10)|1ULL;
    if(argc>4) outpath = argv[4];
    double t0=now_s();
    long long iters=0;

    if(mode==0){
        /* iterated local search with record-to-record acceptance */
        while(now_s()-t0 < tlimit){
            random_seq();
            descend();
            long long locE=E; int locA[N]; memcpy(locA,a,sizeof(a));
            int fails=0;
            while(now_s()-t0 < tlimit){
                perturb(2+rndi(6));
                descend();
                if(E<=locE){
                    if(E<locE){ locE=E; memcpy(locA,a,sizeof(a)); fails=0; }
                    else { memcpy(locA,a,sizeof(a)); fails++; }
                } else {
                    /* accept slightly worse occasionally */
                    if(E<=locE+ (long long)(4+rndi(10)) ){ locE=E; memcpy(locA,a,sizeof(a)); fails++; }
                    else { memcpy(a,locA,sizeof(a)); compute_all(); fails++; }
                }
                if(fails>60){
                    perturb(10+rndi(30)); descend();
                    locE=E; memcpy(locA,a,sizeof(a)); fails=0;
                    if(now_s()-t0>=tlimit) break;
                }
                iters++;
            }
        }
    } else if(mode==1){
        /* simulated annealing, thermal cycling with restarts from best */
        double T0=8.0, T1=0.03;
        int cycle = 400000; /* flips per cycle */
        double tab[4096];
        int haveBest=0;
        while(now_s()-t0<tlimit){
            if(!haveBest || (rnd64()%4)==0){ random_seq(); }
            else { memcpy(a,gbest,sizeof(a)); compute_all(); }
            haveBest=1;
            long long locE=E; int locA[N]; memcpy(locA,a,sizeof(a));
            for(int c=0;c<cycle;c++){
                double frac = (double)c/cycle;
                double T = T0*pow(T1/T0,frac);
                if((c&1023)==0){
                    double invT=1.0/T;
                    for(int d=1;d<4096;d++) tab[d]=exp(-d*invT);
                }
                int j=rndi(N);
                long long d=calc_dE(j);
                if(d<=0 || (d<4096 && (double)(rnd64()>>11)*(1.0/9007199254740992.0) < tab[d])){
                    do_flip(j); E+=d;
                    if(E<gbestE) record();
                    if(E<locE){locE=E;memcpy(locA,a,sizeof(a));}
                }
                if((c&16383)==0 && now_s()-t0>=tlimit) break;
            }
            iters++;
            (void)locA;(void)locE;
        }
    } else if(mode==2){
        /* tabu search over single flips */
        while(now_s()-t0<tlimit){
            random_seq();
            descend();
            int tabu[N]; memset(tabu,0,sizeof(tabu));
            long long bestE=E; int bestA[N]; memcpy(bestA,a,sizeof(a));
            int iter=0, stag=0;
            while(now_s()-t0<tlimit){
                iter++;
                int bj=-1; long long bd=0;
                for(int j=0;j<N;j++){
                    long long d=calc_dE(j);
                    int isTabu = tabu[j]>iter;
                    if(isTabu && !(E+d<bestE)) continue;
                    if(bj<0 || d<bd){bd=d;bj=j;}
                }
                if(bj<0) break;
                long long d=calc_dE(bj); do_flip(bj); E+=d;
                tabu[bj]=iter+ 5 + rndi(6);
                if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); stag=0; if(E<gbestE) record(); }
                else { stag++; if(stag>3000){ memcpy(a,bestA,sizeof(a)); compute_all(); memset(tabu,0,sizeof(tabu)); stag=0;
                        perturb(4+rndi(8)); descend(); if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));} } }
            }
        }
    } else if(mode==3){
        /* legendre seeds + ILS */
        int p=179;
        for(int r=0;r<p && now_s()-t0<tlimit;r++){
            legendre(p,r);
            descend();
            descend2(N);
            long long locE=E; int locA[N]; memcpy(locA,a,sizeof(a));
            for(int it=0; it<400 && now_s()-t0<tlimit; it++){
                perturb(2+rndi(8));
                descend();
                if(E<=locE){ locE=E; memcpy(locA,a,sizeof(a)); }
                else { memcpy(a,locA,sizeof(a)); compute_all(); }
            }
        }
    }
    printf("mode %d bestE %lld score %.0f\n", mode, gbestE, 1e6*(double)N*N/(2.0*(double)gbestE));
    /* final polish of global best with 2-flip descent */
    if(gbestE< (1LL<<62)){
        memcpy(a,gbest,sizeof(a)); compute_all();
        descend(); descend2(N);
        record();
        printf("polished E %lld score %lld\n", gbestE, (long long)(1000000.0*N*N/(2.0*(double)gbestE)));
    }
    return 0;
}

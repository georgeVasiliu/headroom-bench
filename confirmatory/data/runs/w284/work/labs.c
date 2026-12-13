#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define NT (2*N)
#define POP 10

static int sp[3*N];
static int *s = sp + N;
static int C[N], D[NT], V[N], W[N];
static int tabu[N];
static long long E;

static unsigned long long rngstate;
static inline unsigned long long rnd(void){
    rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
    return rngstate;
}
static inline int rndN(int n){ return (int)(rnd()% (unsigned)n); }

static int bests[N];
static long long gbest = 1LL<<60;
static clock_t t0;
static double tlim;

static void write_seq(const char *fn, const int *sq){
    FILE *f=fopen(fn,"w");
    for(int i=0;i<N;i++) fputc(sq[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static double elapsed(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }

static void recompute(void){
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c += s[i]*s[i+k]; C[k]=c; }
    for(int t=0;t<=2*N-2;t++){ int d=0; for(int m=0;m<N;m++){ int mm=t-m; if(mm>=0&&mm<N) d += s[m]*s[mm]; } D[t]=d; }
    for(int i=0;i<N;i++){
        int v=0,w=0;
        for(int k=1;k<N;k++){ int u=s[i-k]+s[i+k]; v += C[k]*u; w += u*u; }
        V[i]=v; W[i]=w;
    }
    long long e=0; for(int k=1;k<N;k++) e += (long long)C[k]*C[k]; E=e;
}
static inline int gainof(int i){ return -4*s[i]*V[i] + 4*W[i]; }

static void doflip(int j){
    int oldg = gainof(j);
    int sj = s[j];
    for(int i=0;i<N;i++){
        if(i==j) continue;
        int d = i>j ? i-j : j-i;
        int s2 = s[2*j-i];
        int Ci = C[d];
        V[i] += -4*sj*Ci - 2*sj*D[i+j] + 8*s[i] + 4*s2;
        W[i] += -4*sj*s[2*i-j];
    }
    for(int k=1;k<N;k++){ int u = s[j-k] + s[j+k]; C[k] += -2*sj*u; }
    for(int t=0;t<=2*N-2;t++){
        if(t==2*j) continue;
        int tj = t-j;
        if(tj<0||tj>=N) continue;
        D[t] += -4*sj*s[tj];
    }
    s[j] = -sj;
    { int v=0,w=0;
      for(int k=1;k<N;k++){ int u=s[j-k]+s[j+k]; v += C[k]*u; w += u*u; }
      V[j]=v; W[j]=w; }
    E += oldg;
}

static void record(void){
    if(E<gbest){ gbest=E; memcpy(bests,s,N*sizeof(int)); write_seq("/work/best.txt",bests); write_seq("/work/solution.txt",bests);
        printf("E=%lld score=%lld t=%.1f\n", gbest, 15842000000LL/gbest, elapsed()); fflush(stdout); }
}

/* tabu search; on return *outseq holds best found during run, returns its energy */
static long long tabu_search(int *outseq, int maxiters, int stall, int tmin, int tmax){
    long long lbest = E;
    memcpy(outseq, s, N*sizeof(int));
    if(E<gbest) record();
    for(int i=0;i<N;i++) tabu[i]=0;
    int lastImp=0;
    for(int iter=1; iter<=maxiters; iter++){
        if((iter&127)==0 && elapsed()>tlim) break;
        int bi=-1, bg=INT_MAX;
        for(int i=0;i<N;i++){
            int gi = gainof(i);
            if(tabu[i]>iter && !(E+gi<gbest)) continue;
            if(gi<bg){bg=gi;bi=i;}
        }
        if(bi<0){ bg=INT_MAX; for(int i=0;i<N;i++){int gi=gainof(i); if(gi<bg){bg=gi;bi=i;}} }
        doflip(bi);
        tabu[bi] = iter + tmin + rndN(tmax-tmin+1);
        if(E<lbest){ lbest=E; memcpy(outseq,s,N*sizeof(int)); lastImp=iter; if(E<gbest) record(); }
        if(iter-lastImp>stall) break;
    }
    return lbest;
}

static int pop[POP][N];
static long long popE[POP];

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):2;
    unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
    tlim = argc>3?atof(argv[3]):10.0;
    int tmin = argc>4?atoi(argv[4]):10;
    int tmax = argc>5?atoi(argv[5]):30;
    int lsiters = argc>6?atoi(argv[6]):4000;
    int lsstall = argc>7?atoi(argv[7]):800;
    rngstate = seed*2654435761ULL + 12345;
    if(rngstate==0) rngstate=88172645463325252ULL;
    memset(sp,0,sizeof(sp));
    t0=clock();

    /* load existing best if present */
    { FILE *g=fopen("/work/best.txt","r");
      if(g){ int c,idx=0; while((c=fgetc(g))!=EOF && idx<N){ if(c=='+') s[idx++]=1; else if(c=='-') s[idx++]=-1; } fclose(g);
        if(idx==N){ recompute(); if(E<gbest){ gbest=E; memcpy(bests,s,N*sizeof(int)); } } } }
    /* start sequence from leg.txt if present */
    int start[N]; int haveStart=0;
    FILE *f=fopen("/work/leg.txt","r");
    if(f){ int c,idx=0; while((c=fgetc(f))!=EOF && idx<N){ if(c=='+') start[idx++]=1; else if(c=='-') start[idx++]=-1; } fclose(f); if(idx==N) haveStart=1; }


    if(mode==3){
        /* iterated tabu search */
        int nmax = argc>8?atoi(argv[8]):15;
        int L = argc>9?atoi(argv[9]):2000;
        if(haveStart) memcpy(s,start,N*sizeof(int)); else for(int i=0;i<N;i++) s[i]=(rnd()&1)?1:-1;
        recompute();
        int cur[N]; long long curE = tabu_search(cur, 200000, 200000, tmin, tmax);
        memcpy(bests,cur,N*sizeof(int)); gbest=curE; write_seq("/work/best.txt",bests);
        printf("init E=%lld\n",curE); fflush(stdout);
        long long rounds=0;
        while(elapsed()<tlim){
            memcpy(s,cur,N*sizeof(int)); recompute();
            int nm = 1 + rndN(nmax);
            for(int q=0;q<nm;q++) s[rndN(N)]*=-1;
            recompute();
            int out[N]; long long oe = tabu_search(out, L, L, tmin, tmax);
            rounds++;
            if(oe<=curE){ if(oe<curE){ curE=oe; memcpy(cur,out,N*sizeof(int)); } }
            if(gbest<curE){ }
        }
        printf("done rounds=%lld bestE=%lld score=%lld\n",rounds,gbest,15842000000LL/gbest);
        return 0;
    }
    if(mode==1){
        if(haveStart){ memcpy(s,start,N*sizeof(int)); } else { for(int i=0;i<N;i++) s[i]=(rnd()&1)?1:-1; }
        recompute();
        int out[N]; tabu_search(out, 2000000000, 1000000000, tmin, tmax);
        if(gbest<1LL<<60) write_seq("/work/best.txt",bests);
        printf("done bestE=%lld score=%lld\n",gbest,15842000000LL/gbest);
        return 0;
    }

    /* memetic */
    for(int p=0;p<POP;p++){
        if(haveStart && p<6){ memcpy(s,start,N*sizeof(int)); int nm=(p==0)?0:(4*p+rndN(6)); for(int q=0;q<nm;q++) s[rndN(N)]*=-1; }
        else for(int i=0;i<N;i++) s[i]=(rnd()&1)?1:-1;
        recompute();
        popE[p]=tabu_search(pop[p], lsiters, lsstall, tmin, tmax);
    }
    { int bo=0; for(int p=1;p<POP;p++) if(popE[p]<popE[bo]) bo=p; printf("pop init best=%lld worst=%lld\n",popE[bo],popE[0]); fflush(stdout); }
    long long iters=0;
    while(elapsed()<tlim){
        int a=rndN(POP), b=rndN(POP);
        if(popE[b]<popE[a]){ int t=a;a=b;b=t; }
        if(a==b) b=rndN(POP);
        /* crossover a (better) with b */
        for(int i=0;i<N;i++) s[i] = (pop[a][i]==pop[b][i]) ? pop[a][i] : ((rnd()&1)?1:-1);
        /* mutation */
        int nm = 1 + rndN(3);
        for(int q=0;q<nm;q++) s[rndN(N)] *= -1;
        recompute();
        int child[N];
        long long ce = tabu_search(child, lsiters, lsstall, tmin, tmax);
        iters++;
        /* replace worst if better and not duplicate */
        int w=0; for(int p=1;p<POP;p++) if(popE[p]>popE[w]) w=p;
        if(ce<popE[w]){
            int dup=0;
            for(int p=0;p<POP;p++) if(memcmp(pop[p],child,N*sizeof(int))==0){dup=1;break;}
            if(!dup){ memcpy(pop[w],child,N*sizeof(int)); popE[w]=ce; }
        }
    }
    if(gbest<1LL<<60) write_seq("/work/best.txt",bests);
    printf("done ls=%lld bestE=%lld score=%lld\n",iters,gbest,15842000000LL/gbest);
    return 0;
}

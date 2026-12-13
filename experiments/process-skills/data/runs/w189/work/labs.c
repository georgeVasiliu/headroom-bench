#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#ifndef N
#define N 178
#endif

static int a[N+1];
static int C[N];
static long long E;
static long long dE[N+1];
static int tabu[N+1];
static int bestA[N+1];
static long long bestE;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){
    rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;
}
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static void computeC(void){
    E = 0;
    for (int k=1;k<N;k++){
        int c=0;
        for (int i=1;i+k<=N;i++) c += a[i]*a[i+k];
        C[k]=c; E += (long long)c*c;
    }
}

static void saveBest(const char*path){
    FILE*f=fopen(path,"w");
    for (int i=1;i<=N;i++) fputc(a[i]>0?'+':'-', f);
    fputc('\n',f);
    fclose(f);
}

/* ---------------- general (single flip) mode ---------------- */
static inline void deltasGen(void){
    for (int i=1;i<=N;i++){
        int ai=a[i];
        long long de=0;
        int kmax = (i-1 > N-i) ? i-1 : N-i;
        for (int k=1;k<=kmax;k++){
            int s=0;
            if (i+k<=N) s+=a[i+k];
            if (k<i) s+=a[i-k];
            int d = -2*ai*s;
            int nv=C[k]+d;
            de += (long long)nv*nv - (long long)C[k]*C[k];
        }
        dE[i]=de;
    }
}
static inline void applyGen(int i){
    int ai=a[i];
    int kmax = (i-1 > N-i) ? i-1 : N-i;
    for (int k=1;k<=kmax;k++){
        int s=0;
        if (i+k<=N) s+=a[i+k];
        if (k<i) s+=a[i-k];
        int d = -2*ai*s;
        C[k]+=d;
    }
    E += dE[i];
    a[i]=-ai;
}

/* ---------------- skew-symmetric mode (pair flips) ---------------- */
static int H = N/2; /* number of pairs */
static inline void deltasSkew(void){
    for (int p=1;p<=H;p++){
        int i=p, j=N+1-p;
        int ai=a[i], aj=a[j];
        long long de=0;
        for (int k=1;k<N;k++){
            int s=0;
            int t;
            t=i+k; if (t<=N && t!=j) s+=ai*a[t];
            t=i-k; if (t>=1 && t!=j) s+=a[t]*ai;
            t=j+k; if (t<=N) s+=aj*a[t];
            t=j-k; if (t>=1 && t!=i) s+=a[t]*aj;
            int d=-2*s;
            int nv=C[k]+d;
            de += (long long)nv*nv - (long long)C[k]*C[k];
        }
        dE[p]=de;
    }
}
static inline void applySkew(int p){
    int i=p, j=N+1-p;
    int ai=a[i], aj=a[j];
    for (int k=1;k<N;k++){
        int s=0,t;
        t=i+k; if (t<=N && t!=j) s+=ai*a[t];
        t=i-k; if (t>=1 && t!=j) s+=a[t]*ai;
        t=j+k; if (t<=N) s+=aj*a[t];
        t=j-k; if (t>=1 && t!=i) s+=a[t]*aj;
        C[k] += -2*s;
    }
    E += dE[p];
    a[i]=-ai; a[j]=-aj;
}

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
    /* args: mode(0=gen,1=skew) seconds seed outfile [infile] tenure_base tenure_range */
    int mode = argc>1?atoi(argv[1]):0;
    double budget = argc>2?atof(argv[2]):10.0;
    rs = argc>3?(unsigned long long)atoll(argv[3])*2654435761ULL+12345:12345;
    const char*out = argc>4?argv[4]:"best.txt";
    int tb = argc>6?atoi(argv[6]):10;
    int tr = argc>7?atoi(argv[7]):10;
    if (mode==1) H=N/2;

    if (argc>5){
        FILE*f=fopen(argv[5],"r");
        if(!f){fprintf(stderr,"cannot open seed file\n");return 1;}
        char buf[100000]; int n=0; int ch;
        while ((ch=fgetc(f))!=EOF){ if(ch=='+'){ if(n<N)a[++n]=1; } else if(ch=='-'){ if(n<N)a[++n]=-1; } }
        fclose(f);
        if (n<N){ /* fill rest randomly */ for(int i=n+1;i<=N;i++) a[i]=(rnd()&1)?1:-1; }
    } else {
        for (int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    }
    if (mode==1){
        /* enforce skew symmetry: a[N+1-i] = (-1)^(i+1) a[i] */
        for (int i=1;i<=H;i++) a[N+1-i] = ((i+1)&1)? a[i] : -a[i];
    }
    computeC();
    memcpy(bestA,a,sizeof(int)*(N+1)); bestE=E;
    fprintf(stderr,"start E=%lld\n",E);

    double t0=now();
    int iter=0;
    for (int i=1;i<=N;i++) tabu[i]=0;
    long long lastImp=0;
    int total= (mode==1)?H:N;
    while (1){
        iter++;
        if ((iter & 1023)==0){ if (now()-t0>budget) break; }
        if (mode==1) deltasSkew(); else deltasGen();
        int bi=-1; long long bv=0;
        int allowAsp = 1;
        for (int i=1;i<=total;i++){
            long long nv = E + dE[i];
            if (tabu[i] > iter && !(nv < bestE)) continue;
            if (bi<0 || nv < bv){ bv=nv; bi=i; }
        }
        if (bi<0){ /* all tabu: pick best overall */
            for (int i=1;i<=total;i++){ long long nv=E+dE[i]; if(bi<0||nv<bv){bv=nv;bi=i;} }
        }
        if (mode==1) applySkew(bi); else applyGen(bi);
        tabu[bi] = iter + tb + rndint(tr>0?tr:1);
        if (E < bestE){
            bestE=E; memcpy(bestA,a,sizeof(int)*(N+1)); lastImp=iter;
            saveBest(out);
            fprintf(stderr,"iter %d E=%lld  t=%.1f\n",iter,bestE,now()-t0);
            if (bestE==0) break;
        }
        if (iter - lastImp > 30000){
            /* restart */
            for (int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
            if (mode==1) for (int i=1;i<=H;i++) a[N+1-i]=((i+1)&1)?a[i]:-a[i];
            computeC();
            for (int i=1;i<=N;i++) tabu[i]=0;
            lastImp=iter;
        }
    }
    /* ensure output file holds best */
    memcpy(a,bestA,sizeof(int)*(N+1));
    saveBest(out);
    printf("bestE %lld\n",bestE);
    fprintf(stderr,"done bestE=%lld iters=%d\n",bestE,iter);
    return 0;
}

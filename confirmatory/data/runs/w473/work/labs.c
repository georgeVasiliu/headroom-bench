// LABS n=178 search: mode 0 = full space, mode 1 = half-skew (89 free bits)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define M 89

static int a[N+2];
static int C[N];        // C[1..N-1]
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }

static void compute_all(void){
    E = 0;
    for (int k=1;k<N;k++){
        int c=0;
        for (int i=1;i+k<=N;i++) c += a[i]*a[i+k];
        C[k]=c; E += (long long)c*c;
    }
}

// energy only (for external checks)
static long long energy_only(void){
    long long e=0;
    for (int k=1;k<N;k++){
        int c=0;
        for (int i=1;i+k<=N;i++) c += a[i]*a[i+k];
        e += (long long)c*c;
    }
    return e;
}

static int flip1, flip2;
static inline int aval(int i){
    int v=a[i];
    if (i==flip1||i==flip2) v=-v;
    return v;
}

// compute dC[1..N-1] for flipping {p,q} (q=0 -> single) ; returns deltaE
static long long delta_all(int p,int q,int *dC){
    flip1=p; flip2=q;
    long long dE=0;
    for (int k=1;k<N;k++){
        int idx[4]; int m=0;
        idx[m++]=p; if(q) idx[m++]=q;
        if (p-k>=1) idx[m++]=p-k;
        if (q&&q-k>=1) idx[m++]=q-k;
        int d=0;
        for (int t=0;t<m;t++){
            int i=idx[t];
            if (i<1||i>N-k) continue;
            int dup=0;
            for (int u=0;u<t;u++) if (idx[u]==i){dup=1;break;}
            if (dup) continue;
            d += aval(i)*aval(i+k) - a[i]*a[i+k];
        }
        dC[k]=d;
        dE += 2LL*C[k]*d + (long long)d*d;
    }
    return dE;
}

static void apply_flip(int p,int q,int *dC){
    for (int k=1;k<N;k++) C[k]+=dC[k];
    a[p]=-a[p]; if(q) a[q]=-a[q];
    E = 0; // recomputed cheaply below
    for (int k=1;k<N;k++) E += (long long)C[k]*C[k];
}

static int best_a[N+2];
static long long best_E;
static int have_best=0;

static void save_best(const char *path){
    FILE *f=fopen(path,"w");
    for (int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f);
    fclose(f);
}

static void build_halfskew(int *b){
    for (int i=1;i<=M;i++) a[i]=b[i];
    for (int i=1;i<=M;i++) a[N+1-i] = ((i&1)?-1:1)*a[i];
}

int main(int argc,char**argv){
    int mode = argc>1?atoi(argv[1]):1;
    double tlimit = argc>2?atof(argv[2]):10.0;
    rs = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
    const char *outpath = argc>4?argv[4]:"best_seq.txt";
    int maxstag = argc>5?atoi(argv[5]):2000;

    clock_t t0=clock();
    int nb = (mode==1)? M : N;   // number of moves
    int *dC = malloc(sizeof(int)*(N+2));
    int *dCbest = malloc(sizeof(int)*(N+2));
    int *tabu = malloc(sizeof(int)*(N+2));
    long long iter=0;

    best_E = -1;
    while ((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        // random init
        if (mode==1){
            int b[M+2];
            for (int i=1;i<=M;i++) b[i]=(rnd()&1)?1:-1;
            build_halfskew(b);
        } else {
            for (int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
        }
        compute_all();
        for (int i=1;i<=N;i++) tabu[i]=0;
        if (best_E<0 || E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); have_best=1; save_best(outpath); }
        int stag=0;
        long long it=0;
        int localbest=(int)E;
        while (stag<maxstag){
            it++; iter++;
            // evaluate all moves
            long long bestd=0; int bestp=-1; int aspiration=0;
            long long bestd2=0; int bestp2=-1; // best even if tabu
            for (int p=1;p<=nb;p++){
                int q = (mode==1)? (N+1-p) : 0;
                long long d = delta_all(p,q,dC);
                int isT = (tabu[p]>it);
                if (!isT){
                    if (bestp<0 || d<bestd){ bestd=d; bestp=p; }
                }
                if (bestp2<0 || d<bestd2){ bestd2=d; bestp2=p; }
            }
            int chosen=-1;
            // aspiration: tabu but would improve global best
            if (bestp>=0 && E+bestd < best_E) { chosen=bestp; }
            else if (bestp>=0) chosen=bestp;
            else {
                // all tabu: take best non-improving but allowed if it improves global best
                if (E+bestd2<best_E) chosen=bestp2;
            }
            if (chosen<0){ break; }
            // recompute dC for chosen
            int q=(mode==1)?(N+1-chosen):0;
            long long d = delta_all(chosen,q,dCbest);
            (void)d;
            apply_flip(chosen,q,dCbest);
            // tabu tenure
            int ten = nb/2 + rndi(nb/2+2);
            tabu[chosen] = (int)it + ten;
            if (E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); save_best(outpath); stag=0; }
            else stag++;
            if (E<localbest) localbest=(int)E;
        }
    }
    fprintf(stderr,"mode=%d best_E=%lld iters=%lld\n",mode,best_E,iter);
    // verify best
    memcpy(a,best_a,sizeof(a));
    long long chk=energy_only();
    fprintf(stderr,"check E=%lld\n",chk);
    save_best(outpath);
    printf("%lld\n",chk);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define NMAX 256
static int n = 178;
static signed char a[NMAX];
static int C[NMAX];
static int E;
static int tabu[NMAX];
static signed char besta[NMAX];
static int bestE;
static const char *outfile;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned int xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static inline double rnd01(void){ return (xr()>>8)*(1.0/16777216.0); }

static void compute_all(void){
    E=0;
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}
}
static void save_best(void){
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static inline int deltaE(int i){
    int ai=a[i]; int s=0;
    int lo = i < n-1-i ? i : n-1-i;
    for(int k=1;k<=lo;k++){
        int d=-2*ai*(a[i-k]+a[i+k]);
        int c=C[k]; s+=c*d*2+d*d;
    }
    for(int k=lo+1;k<=i;k++){ int d=-2*ai*a[i-k]; int c=C[k]; s+=c*d*2+d*d; }
    for(int k=lo+1;i+k<n;k++){ int d=-2*ai*a[i+k]; int c=C[k]; s+=c*d*2+d*d; }
    return s;
}
static inline void do_flip(int i){
    int ai=a[i];
    int lo = i < n-1-i ? i : n-1-i;
    for(int k=1;k<=lo;k++) C[k]+= -2*ai*(a[i-k]+a[i+k]);
    for(int k=lo+1;k<=i;k++) C[k]+= -2*ai*a[i-k];
    for(int k=lo+1;i+k<n;k++) C[k]+= -2*ai*a[i+k];
    a[i]=-ai;
}
int main(int argc,char**argv){
    double secs = argc>1?atof(argv[1]):5.0;
    if(argc>2) rs = strtoull(argv[2],0,10);
    int tenLo = argc>3?atoi(argv[3]):n/2;
    int tenHi = argc>4?atoi(argv[4]):n/2;
    int runlen = argc>5?atoi(argv[5]):200000;
    outfile = argc>6?argv[6]:"/work/best.txt";
    bestE=INT_MAX;
    for(int i=0;i<n;i++)a[i]= (xr()&1)?1:-1;
    compute_all();
    bestE=E; memcpy(besta,a,n); save_best();
    clock_t t0=clock();
    long long iters=0;
    int sinceBest=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
        int bestdE=INT_MAX,bi=-1;
        for(int i=0;i<n;i++){
            int d=deltaE(i);
            if(tabu[i]>iters && !(E+d<bestE)) continue;
            if(d<bestdE){bestdE=d;bi=i;}
        }
        do_flip(bi);
        E+=bestdE;
        iters++;
        int ten = tenLo + (int)(rnd01()*(tenHi-tenLo+1));
        tabu[bi]=iters+ten;
        if(E<bestE){ bestE=E; memcpy(besta,a,n); save_best(); sinceBest=0; }
        else sinceBest++;
        if(sinceBest>runlen){
            for(int i=0;i<n;i++)a[i]=(xr()&1)?1:-1;
            compute_all();
            memset(tabu,0,sizeof(tabu));
            sinceBest=0;
        }
    }
    fprintf(stderr,"iters=%lld bestE=%d\n",iters,bestE);
    return 0;
}

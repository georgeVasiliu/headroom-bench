#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define NN 256
static int n=178;
static int ap[3*NN];
#define a (ap+NN)
static int C[NN], g[NN], h[NN], dEv[NN], basev[NN];
static int E, bestE;
static int tabu[NN];
static const char *outfile;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned int xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>32);}
static inline double rnd01(void){return (xr()>>8)*(1.0/16777216.0);}

static void compute_all(void){
    E=0;
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}
}
static void save_best(void){
    FILE*f=fopen(outfile,"w");
    for(int i=0;i<n;i++)fputc(a[i]>0?'+':'-',f);
    fputc('\n',f);fclose(f);
}
static void setup_base(void){
    for(int i=0;i<n;i++){
        int m = i < n-1-i ? i : n-1-i;
        int z = (n-1) - (i > n-1-i ? i : n-1-i);
        int o = (n-1)-m-z;
        basev[i] = 8*m + 4*o;
    }
}
static inline void eval_all(void){
    int *G=g,*H=h;
    for(int i=0;i<n;i++){G[i]=0;H[i]=0;}
    for(int k=1;k<n;k++){
        int ck=C[k];
        const int *p1=ap+NN-k, *p2=ap+NN+k;
        for(int i=0;i<n;i++){
            G[i]+=ck*(p1[i]+p2[i]);
            H[i]+=p1[i]*p2[i];
        }
    }
    for(int i=0;i<n;i++) dEv[i]=basev[i]+8*H[i]-4*a[i]*G[i];
}
static inline void do_flip(int i){
    int ai=a[i];
    for(int k=1;k<n;k++) C[k]+= -2*ai*(ap[NN+i-k]+ap[NN+i+k]);
    a[i]=-ai;
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):5.0;
    if(argc>2)rs=strtoull(argv[2],0,10);
    int tenLo=argc>3?atoi(argv[3]):5;
    int tenHi=argc>4?atoi(argv[4]):10;
    int runlen=argc>5?atoi(argv[5]):1000000000;
    outfile=argc>6?argv[6]:"/work/best.txt";
    int kick=argc>7?atoi(argv[7]):-1; /* -1 => random restart, else flip that many bits of best */
    bestE=INT_MAX;
    memset(ap,0,sizeof(ap));
    for(int i=0;i<n;i++)a[i]=(xr()&1)?1:-1;
    compute_all(); setup_base();
    bestE=E; save_best();
    clock_t t0=clock();
    long long iters=0; int sinceBest=0;
    int *besta=malloc(sizeof(int)*NN); memcpy(besta,a,sizeof(int)*NN);
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        eval_all();
        int bd=INT_MAX,bi=-1;
        for(int i=0;i<n;i++){
            int d=dEv[i];
            if(tabu[i]>iters && !(E+d<bestE)) continue;
            if(d<bd){bd=d;bi=i;}
        }
        do_flip(bi); E+=bd; iters++;
        tabu[bi]=(int)(iters+tenLo+(int)(rnd01()*(tenHi-tenLo+1)));
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(int)*NN);save_best();sinceBest=0;fprintf(stderr,"%.1f %d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE);}
        else if(++sinceBest>runlen){
            if(kick<0){ for(int i=0;i<n;i++)a[i]=(xr()&1)?1:-1; }
            else { memcpy(a,besta,sizeof(int)*NN);
                   for(int j=0;j<kick;j++){int i=(int)(rnd01()*n); if(i>=n)i=n-1; a[i]=-a[i];} }
            compute_all(); memset(tabu,0,sizeof(tabu)); sinceBest=0;
        }
    }
    fprintf(stderr,"iters=%lld bestE=%d\n",iters,bestE);
    return 0;
}

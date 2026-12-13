#include <math.h>
#include "lib.h"
static int g[NN];
static int idx[NN]; static int lam[NN];
static int bestE; static const char*outfile;
static inline int cmpi(const void*x,const void*y){
    int ia=*(const int*)x,ib=*(const int*)y;
    if(lam[ia]!=lam[ib]) return lam[ib]-lam[ia];
    return ia-ib;
}
static void compute_g(void){
    for(int i=0;i<m;i++) g[i]=0;
    for(int k=1;k<m;k++){int ck=C[k];const int*p1=ap+OFF-k,*p2=ap+OFF+k;
        for(int i=0;i<m;i++) g[i]+=ck*(p1[i]+p2[i]);}
}
static inline void do_flip(int i){
    int ai=a[i];
    for(int k=1;k<m;k++) C[k]+= -2*ai*(ap[OFF+i-k]+ap[OFF+i+k]);
    a[i]=-ai;
}
static double cum[NN];
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):5.0;
    if(argc>2)rs=strtoull(argv[2],0,10);
    double tau=argc>3?atof(argv[3]):1.4;
    int kick=argc>4?atoi(argv[4]):5;
    int runlen=argc>5?atoi(argv[5]):100000;
    outfile=argc>6?argv[6]:"/work/eo.txt";
    const char*init=argc>7?argv[7]:"";
    m=178;
    if(init[0]){FILE*f=fopen(init,"r");int c,cnt=0,tmp[NN];
        while((c=fgetc(f))!=EOF){if(c=='+')tmp[cnt++]=1;else if(c=='-')tmp[cnt++]=-1;} fclose(f);
        if(cnt!=m){fprintf(stderr,"bad init %d\n",cnt);return 1;} memcpy(a,tmp,sizeof(int)*m);
    } else for(int i=0;i<m;i++)a[i]=(xr()&1)?1:-1;
    compute_all();
    bestE=E; save_seq(outfile,a,m);
    int bs[NN]; memcpy(bs,a,sizeof(int)*NN);
    /* cumulative distribution for rank selection */
    double z=0; for(int r=1;r<=m;r++){z+=pow(r,-tau);cum[r]=z;}
    for(int r=1;r<=m;r++)cum[r]/=z;
    clock_t t0=clock(); long long iters=0; int since=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        compute_g();
        for(int i=0;i<m;i++){lam[i]=a[i]*g[i];idx[i]=i;}
        qsort(idx,m,sizeof(int),cmpi);
        double u=rnd01(); int r=1; while(r<m && cum[r]<u)r++;
        do_flip(idx[r-1]); iters++;
        /* recompute E exactly cheaply: E = 0.5*sum a_i g_i */
        long long s=0; for(int i=0;i<m;i++) s+=(long long)a[i]*g[i]; /* stale g, only for tracking */
        (void)s;
        /* recompute E from C */
        int ee=0; for(int k=1;k<m;k++) ee+=C[k]*C[k]; E=ee;
        if(E<bestE){bestE=E;memcpy(bs,a,sizeof(int)*NN);save_seq(outfile,a,m);since=0;
            fprintf(stderr,"%.1f %d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE);}
        else if(++since>runlen){
            memcpy(a,bs,sizeof(int)*NN);
            for(int j=0;j<kick;j++){int i=(int)(rnd01()*m);if(i>=m)i=m-1;a[i]=-a[i];}
            compute_all(); since=0;
        }
    }
    fprintf(stderr,"EO iters=%lld bestE=%d\n",iters,bestE);
    return 0;
}

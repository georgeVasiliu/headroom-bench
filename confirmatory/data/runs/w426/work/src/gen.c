#include "lib.h"
static int g[NN],h[NN],dEv[NN],basev[NN],tabu[NN];
static int bestE; static int besta[NN]; static const char*outfile;
static void eval_all(void){
    for(int i=0;i<m;i++){g[i]=0;h[i]=0;}
    for(int k=1;k<m;k++){int ck=C[k];const int*p1=ap+OFF-k,*p2=ap+OFF+k;
        for(int i=0;i<m;i++){g[i]+=ck*(p1[i]+p2[i]);h[i]+=p1[i]*p2[i];}}
    for(int i=0;i<m;i++) dEv[i]=basev[i]+8*h[i]-4*a[i]*g[i];
}
static inline void do_flip(int i){
    int ai=a[i];
    for(int k=1;k<m;k++) C[k]+= -2*ai*(ap[OFF+i-k]+ap[OFF+i+k]);
    a[i]=-ai;
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):5.0;
    if(argc>2)rs=strtoull(argv[2],0,10);
    int tenLo=argc>3?atoi(argv[3]):5, tenHi=argc>4?atoi(argv[4]):10;
    int runlen=argc>5?atoi(argv[5]):20000;
    outfile=argc>6?argv[6]:"/work/gen.txt";
    int kick=argc>7?atoi(argv[7]):3;
    const char*init=argc>8?argv[8]:"";
    m=178;
    if(init[0]){
        FILE*f=fopen(init,"r"); if(!f){fprintf(stderr,"no init\n");return 1;}
        int c,cnt=0; int tmp[NN];
        while((c=fgetc(f))!=EOF){ if(c=='+')tmp[cnt++]=1; else if(c=='-')tmp[cnt++]=-1; }
        fclose(f);
        if(cnt!=178){fprintf(stderr,"init len %d\n",cnt);return 1;}
        memcpy(a,tmp,sizeof(int)*178);
    } else { for(int i=0;i<m;i++)a[i]=(xr()&1)?1:-1; }
    compute_all();
    for(int i=0;i<m;i++){int mm=i<m-1-i?i:m-1-i;int z=(m-1)-(i>m-1-i?i:m-1-i);int o=(m-1)-mm-z;basev[i]=8*mm+4*o;}
    bestE=E; memcpy(besta,a,sizeof(int)*NN); save_seq(outfile,a,m);
    memset(tabu,0,sizeof(tabu));
    clock_t t0=clock(); long long iters=0; int since=0;
    int *bs=malloc(sizeof(int)*NN); memcpy(bs,a,sizeof(int)*NN);
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        eval_all();
        int bd=INT_MAX,bi=-1;
        for(int i=0;i<m;i++){int d=dEv[i]; if(tabu[i]>iters && !(E+d<bestE))continue; if(d<bd){bd=d;bi=i;}}
        if(bi<0)bi=0;
        do_flip(bi); E+=bd; iters++;
        tabu[bi]=(int)(iters+tenLo+(int)(rnd01()*(tenHi-tenLo+1)));
        if(E<bestE){bestE=E;memcpy(bs,a,sizeof(int)*NN);save_seq(outfile,a,m);since=0;
            fprintf(stderr,"%.1f %d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE);}
        else if(++since>runlen){
            memcpy(a,bs,sizeof(int)*NN);
            for(int j=0;j<kick;j++){int i=(int)(rnd01()*m); if(i>=m)i=m-1; a[i]=-a[i];}
            compute_all(); memset(tabu,0,sizeof(tabu)); since=0;
        }
    }
    fprintf(stderr,"GEN iters=%lld bestE=%d\n",iters,bestE);
    return 0;
}

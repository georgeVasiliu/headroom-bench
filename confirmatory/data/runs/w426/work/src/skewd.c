#include "lib.h"
static int b178E=INT_MAX; static int b178[NN];
/* skew-symmetric search for odd m: a[m-1-p] = (-1)^p a[p] */
static int g[NN],h[NN],dEv[NN],basev[NN],tabu[NN];
static int bestE; static int besta[NN];
static const char*outfile;
static void eval_skew(void){
    for(int i=0;i<m;i++){g[i]=0;h[i]=0;}
    for(int k=1;k<m;k++){int ck=C[k];const int*p1=ap+OFF-k,*p2=ap+OFF+k;
        for(int i=0;i<m;i++){g[i]+=ck*(p1[i]+p2[i]);h[i]+=p1[i]*p2[i];}}
    for(int i=0;i<m;i++) dEv[i]=basev[i]+8*h[i]-4*a[i]*g[i];
}
static inline int dEpair(int i,int j){ /* i<j */
    int ai=a[i],aj=a[j],kd=j-i,s=0;
    for(int k=1;k<m;k++){
        int t=-2*ai*(ap[OFF+i-k]+ap[OFF+i+k])-2*aj*(ap[OFF+j-k]+ap[OFF+j+k]);
        if(k==kd)t+=4*ai*aj;
        int c=C[k]; s+=2*c*t+t*t;
    }
    return s;
}
static inline void flipPair(int i,int j){
    int ai=a[i],aj=a[j],kd=j-i;
    for(int k=1;k<m;k++) C[k]+= -2*ai*(ap[OFF+i-k]+ap[OFF+i+k])-2*aj*(ap[OFF+j-k]+ap[OFF+j+k]);
    C[kd]+=4*ai*aj;
    a[i]=-ai; a[j]=-aj;
}

static void track_deletions(void){
    int b[NN];
    for(int p=0;p<m;p++){
        int q=0; for(int i=0;i<m;i++) if(i!=p) b[q++]=a[i];
        int E2=0;
        for(int k=1;k<q;k++){int c=0;for(int i=0;i+k<q;i++)c+=b[i]*b[i+k];E2+=c*c;}
        if(E2<b178E){b178E=E2;memcpy(b178,b,sizeof(int)*q);
            FILE*f=fopen("/work/best178_auto.txt","w");
            for(int i=0;i<q;i++)fputc(b[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
            fprintf(stderr,"B178 %d\n",E2);}
    }
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):5.0;
    if(argc>2)rs=strtoull(argv[2],0,10);
    int tenLo=argc>3?atoi(argv[3]):5, tenHi=argc>4?atoi(argv[4]):10;
    int runlen=argc>5?atoi(argv[5]):1000000000;
    outfile=argc>6?argv[6]:"/work/skew.txt";
    m=179;
    int half=(m-1)/2; /* free vars 0..half */
    for(int i=0;i<m;i++){a[i]=(xr()&1)?1:-1;}
    for(int p=0;p<=half;p++){ int s=((p&1)?-1:1); a[m-1-p]=s*a[p]; }
    compute_all();
    for(int i=0;i<m;i++){int mm=i<m-1-i?i:m-1-i;int z=(m-1)-(i>m-1-i?i:m-1-i);int o=(m-1)-mm-z;basev[i]=8*mm+4*o;}
    bestE=E; memcpy(besta,a,sizeof(int)*NN); save_seq(outfile,a,m);
    memset(tabu,0,sizeof(tabu));
    clock_t t0=clock(); long long iters=0; int since=0;
    int *bs=malloc(sizeof(int)*NN); memcpy(bs,a,sizeof(int)*NN);
    while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
        eval_skew();
        int bd=INT_MAX,bi=-1;
        for(int p=0;p<=half;p++){
            int j=m-1-p,d;
            if(j==p){d=dEv[p]; if(tabu[p]>iters && !(E+d<bestE))continue;}
            else{ d=dEpair(p,j); if((tabu[p]>iters||tabu[j]>iters) && !(E+d<bestE))continue; }
            if(d<bd){bd=d;bi=p;}
        }
        if(bi<0)bi=0;
        { int j=m-1-bi;
          if(j==bi){ /* center single flip */
             int ai=a[bi];
             for(int k=1;k<m;k++)C[k]+=-2*ai*(ap[OFF+bi-k]+ap[OFF+bi+k]);
             a[bi]=-ai;
          } else flipPair(bi,j);
        }
        E+=bd; iters++;
        tabu[bi]=(int)(iters+tenLo+(int)(rnd01()*(tenHi-tenLo+1)));
        if(E<bestE){bestE=E;memcpy(bs,a,sizeof(int)*NN);save_seq(outfile,a,m);since=0;track_deletions();
            fprintf(stderr,"%.1f %d\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE);}
        else if(++since>runlen){track_deletions();
            for(int i=0;i<m;i++)a[i]=(xr()&1)?1:-1;
            for(int p=0;p<=half;p++){int s=((p&1)?-1:1);a[m-1-p]=s*a[p];}
            compute_all(); memset(tabu,0,sizeof(tabu)); since=0;
        }
    }
    fprintf(stderr,"SKEW iters=%lld bestE=%d\n",iters,bestE);
    return 0;
}

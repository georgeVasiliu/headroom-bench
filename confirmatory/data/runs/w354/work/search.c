#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int M[N+1];
static int off[N+1];
static int *S;
static int *x; /* 1..N */
static int ndiv[N+1];
static int divs[N+1][32];
static long long Ecur;

static double urand(){ return (double)rand()/((double)RAND_MAX+1.0); }

static void setup(){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]; }
    S=malloc(sizeof(int)*(off[N]+M[N]+1));
    x=malloc(sizeof(int)*(N+1));
    for(int i=1;i<=N;i++) ndiv[i]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
}

static long long fullcost(){
    long long t=0;
    for(int d=1;d<=N;d++){
        int s=0;
        for(int m=1;m<=M[d];m++){ s+=x[m*d]; S[off[d]+m-1]=s; t+=(long long)s*s; }
    }
    return t;
}

/* cost change if x[i] flipped */
static long long dcost(int i){
    int v=x[i]; int delta=-2*v;
    long long tot=0;
    for(int k=0;k<ndiv[i];k++){
        int d=divs[i][k]; int j=i/d; int Md=M[d];
        int T=0;
        for(int m=j;m<=Md;m++) T+=S[off[d]+m-1];
        int cnt=Md-j+1;
        tot += 2*(long long)delta*T + (long long)delta*delta*cnt;
    }
    return tot;
}
static void apply(int i){
    int v=x[i]; int delta=-2*v; x[i]=-v;
    for(int k=0;k<ndiv[i];k++){
        int d=divs[i][k]; int j=i/d; int Md=M[d];
        for(int m=j;m<=Md;m++) S[off[d]+m-1]+=delta;
    }
}
static void save(const char*path,long long e){
    FILE*f=fopen(path,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"saved E=%lld score=%lld\n",e,(long long)(1000000000LL/e));
}

int main(int argc,char**argv){
    setup();
    unsigned seed = argc>1? (unsigned)atoi(argv[1]) : 1;
    srand(seed);
    int mode = argc>2? atoi(argv[2]) : 0;
    long long iters = argc>3? atoll(argv[3]) : 1000000;
    const char* initfile = argc>4? argv[4] : "";
    /* init */
    if(strlen(initfile)>0){
        FILE*f=fopen(initfile,"r"); char c; int i=1;
        while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} }
        fclose(f);
    } else {
        for(int i=1;i<=N;i++) x[i] = (rand()&1)?1:-1;
    }
    if(mode==1){ /* greedy */
        for(int i=1;i<=N;i++){ x[i]=0; }
        for(int i=1;i<=N;i++){
            x[i]=1; long long e1=fullcost(); /* note: unset positions after i are 0 */
            x[i]=-1; long long e2=fullcost();
            x[i] = (e1<=e2)?1:-1;
        }
        Ecur=fullcost(); save("sol_greedy.txt",Ecur); printf("greedy %lld\n",Ecur); return 0;
    }
    Ecur=fullcost();
    long long best=Ecur; int *bx=malloc(sizeof(int)*(N+1)); memcpy(bx,x,sizeof(int)*(N+1));
    fprintf(stderr,"start E=%lld\n",Ecur);
    double T=atof(getenv("T0")?getenv("T0"):"40.0");
    double Tend=atof(getenv("TEND")?getenv("TEND"):"0.02");
    long long per = iters;
    for(long long it=0; it<per; it++){
        double frac=(double)it/(double)per;
        double temp=T*pow(Tend/T,frac);
        int i=1+rand()%N;
        long long dc=dcost(i);
        if(dc<=0 || urand()<exp(-(double)dc/temp)){
            apply(i); Ecur+=dc;
            if(Ecur<best){ best=Ecur; memcpy(bx,x,sizeof(int)*(N+1)); }
        }
        if((it&0xFFFFF)==0 && it>0){ fprintf(stderr,"it=%lld E=%lld best=%lld T=%.3f\n",it,Ecur,best,temp); }
    }
    /* restore best and save */
    memcpy(x,bx,sizeof(int)*(N+1));
    Ecur=fullcost();
    save(getenv("OUT")?getenv("OUT"):"sol_best.txt",Ecur);
    printf("final %lld\n",Ecur);
    return 0;
}

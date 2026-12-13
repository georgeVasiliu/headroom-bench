#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int M[N+1], off[N+1], ndiv[N+1], divs[N+1][32];
static int *S, *x; static long long Ec;
static int *bx, *cx; static long long bestE=1LL<<60, lastsaved=1LL<<60;
static double urand(){ return (double)rand()/((double)RAND_MAX+1.0); }
static int perm[N+1];

static void setup(){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]; }
    S=malloc(sizeof(int)*(off[N]+M[N]+1));
    x=malloc(sizeof(int)*(N+1)); bx=malloc(sizeof(int)*(N+1)); cx=malloc(sizeof(int)*(N+1));
    for(int i=1;i<=N;i++) ndiv[i]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
}
static long long fullcost(){
    long long t=0;
    for(int d=1;d<=N;d++){ int s=0;
        for(int m=1;m<=M[d];m++){ s+=x[m*d]; S[off[d]+m-1]=s; t+=(long long)s*s; } }
    return t;
}
static long long dcost(int i){
    int delta=-2*x[i]; long long tot=0;
    for(int k=0;k<ndiv[i];k++){
        int d=divs[i][k], j=i/d, Md=M[d], T=0;
        for(int m=j;m<=Md;m++) T+=S[off[d]+m-1];
        int cnt=Md-j+1;
        tot += 2*(long long)delta*T + (long long)delta*delta*cnt;
    }
    return tot;
}
static void apply(int i){
    int delta=-2*x[i]; x[i]=-x[i];
    for(int k=0;k<ndiv[i];k++){ int d=divs[i][k], j=i/d, Md=M[d];
        for(int m=j;m<=Md;m++) S[off[d]+m-1]+=delta; }
}
static void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void shuffle(){
    for(int i=1;i<=N;i++) perm[i]=i;
    for(int i=N;i>1;i--){ int j=1+rand()%i; int t=perm[i];perm[i]=perm[j];perm[j]=t; }
}
static long long descend(){
    int improved=1;
    while(improved){
        improved=0; shuffle();
        for(int c=1;c<=N;c++){ int i=perm[c]; long long dc=dcost(i);
            if(dc<0){ apply(i); Ec+=dc; improved=1; } }
    }
    return Ec;
}
static void greedyInit(){
    for(int i=1;i<=N;i++) x[i]=0;
    shuffle();
    for(int c=1;c<=N;c++){
        int i=perm[c];
        x[i]=1; long long e1=fullcost();  /* zeros elsewhere: only affects prefix terms */
        x[i]=-1; long long e2=fullcost();
        x[i]=(e1<=e2)?1:-1;
    }
    Ec=fullcost();
}
int main(int argc,char**argv){
    setup();
    srand(argc>1?atoi(argv[1]):1);
    long long iters=argc>2?atoll(argv[2]):3000;
    int mode=argc>3?atoi(argv[3]):0; /* 0 greedy init, 1 random init, 2 file */
    const char*init=argc>4?argv[4]:"";
    const char*out=getenv("OUT")?getenv("OUT"):"sol_ils.txt";
    double thr=argc>5?atof(argv[5]):0.0;
    if(mode==2){
        FILE*f=fopen(init,"r"); char c; int i=1;
        while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} }
        fclose(f); Ec=fullcost();
    } else if(mode==1){ for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1; Ec=fullcost(); }
    else greedyInit();
    descend();
    bestE=Ec; memcpy(bx,x,sizeof(int)*(N+1)); lastsaved=bestE; save(out);
    fprintf(stderr,"init descend E=%lld\n",Ec);
    for(long long it=0;it<iters;it++){
        memcpy(cx,x,sizeof(int)*(N+1));
        long long saved=Ec;
        int k=1+rand()%20;
        for(int t=0;t<k;t++){ int i=1+rand()%N; apply(i); }
        Ec=fullcost();
        descend();
        if(Ec<bestE){ bestE=Ec; memcpy(bx,x,sizeof(int)*(N+1));
            if(bestE<lastsaved){ lastsaved=bestE; save(out); } }
        if(Ec < saved + thr){ /* keep */ }
        else { memcpy(x,cx,sizeof(int)*(N+1)); Ec=fullcost(); }
        if((it%200)==0) fprintf(stderr,"it=%lld cur=%lld best=%lld\n",it,Ec,bestE);
    }
    if(bestE<lastsaved) save(out);
    printf("BEST %lld score %lld\n",bestE,1000000000LL/bestE);
    return 0;
}

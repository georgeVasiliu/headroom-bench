#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int M[N+1], off[N+1], ndiv[N+1], divs[N+1][32];
static int *S,*x; static long long Ec;
static int *A; static long long *d1;
static int *bx,*cx; static long long bestE,lastsaved;
static double urand(){ return (double)rand()/((double)RAND_MAX+1.0); }
static void setup(){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]; }
    S=malloc(sizeof(int)*(off[N]+M[N]+1)); x=malloc(sizeof(int)*(N+1));
    A=calloc((size_t)N*N,sizeof(int)); d1=malloc(sizeof(long long)*(N+1));
    bx=malloc(sizeof(int)*(N+1)); cx=malloc(sizeof(int)*(N+1));
    for(int i=1;i<=N;i++) ndiv[i]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
    for(int d=1;d<=N;d++){ int Md=M[d];
        for(int a=d;a<=N;a+=d) for(int b=d;b<=N;b+=d){ if(a==b) continue;
            int mx=a>b?a:b; A[(a-1)*N+(b-1)] += Md - mx/d + 1; } }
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
    FILE*g=fopen(path,"w");
    for(int a=1;a<=N;a++) fputc(bx[a]>0?'+':'-',g);
    fputc('\n',g); fclose(g);
}
static int tripleMove(void){
    for(int a=1;a<=N;a++) d1[a]=dcost(a);
    long long bp=0; int pi=0,pj=0,pk=0;
    for(int a=1;a<N-1;a++){
        long long xa=x[a]; int base=(a-1)*N;
        for(int b=a+1;b<N;b++){
            long long w=d1[a]+d1[b]+8LL*xa*x[b]*A[base+b-1];
            long long xb=x[b]; int baseb=(b-1)*N;
            for(int c=b+1;c<=N;c++){
                long long v=w+d1[c]+8LL*x[c]*(xa*A[base+c-1]+xb*A[baseb+c-1]);
                if(v<bp){ bp=v; pi=a; pj=b; pk=c; } } } }
    if(bp<0){ apply(pi); apply(pj); apply(pk); Ec+=bp; return 1; }
    return 0;
}
static void descend2(int usePair){
    int progress=1;
    while(progress){
        progress=0;
        int imp=1;
        while(imp){
            imp=0;
            for(int a=1;a<=N;a++){ long long dc=dcost(a); if(dc<0){ apply(a); Ec+=dc; imp=1; progress=1; } }
        }
        if(!usePair) break;
        for(int a=1;a<=N;a++) d1[a]=dcost(a);
        long long bp=0; int pi=0,pj=0;
        for(int a=1;a<N;a++){ long long xa=8LL*x[a]; int base=(a-1)*N;
            for(int b=a+1;b<=N;b++){
                long long v=d1[a]+d1[b]+xa*x[b]*A[base+b-1];
                if(v<bp){ bp=v; pi=a; pj=b; } } }
        if(bp<0){ apply(pi); apply(pj); Ec+=bp; progress=1; continue; }
        if(usePair>=2 && tripleMove()) progress=1;
    }
}
int main(int argc,char**argv){
    setup();
    srand(argc>1?atoi(argv[1]):1);
    long long iters=argc>2?atoll(argv[2]):1000;
    const char*init=argc>3?argv[3]:"";
    const char*out=getenv("OUT")?getenv("OUT"):"sol_ils2.txt";
    long long thr=argc>4?atoll(argv[4]):0;
    int kmax=argc>5?atoi(argv[5]):30;
    int usePair=argc>6?atoi(argv[6]):1;
    if(strlen(init)){ FILE*f=fopen(init,"r"); char c; int i=1;
        while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} } fclose(f); }
    else for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
    Ec=fullcost(); descend2(usePair);
    bestE=Ec; memcpy(bx,x,sizeof(int)*(N+1)); lastsaved=bestE; save(out);
    fprintf(stderr,"init %lld\n",Ec);
    for(long long it=0;it<iters;it++){
        memcpy(cx,x,sizeof(int)*(N+1)); long long saved=Ec;
        int k=1+rand()%kmax;
        for(int t=0;t<k;t++){ int i=1+rand()%N; x[i]=-x[i]; }
        Ec=fullcost(); descend2(usePair);
        if(Ec<bestE){ bestE=Ec; memcpy(bx,x,sizeof(int)*(N+1));
            if(bestE<lastsaved){ lastsaved=bestE; save(out); } }
        if(Ec<=saved+thr){ } else { memcpy(x,cx,sizeof(int)*(N+1)); Ec=fullcost(); }
        if((it%100)==0) fprintf(stderr,"it=%lld cur=%lld best=%lld\n",it,Ec,bestE);
    }
    if(bestE<lastsaved) save(out);
    printf("BEST %lld score %lld\n",bestE,1000000000LL/bestE);
    return 0;
}

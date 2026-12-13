#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
#define R 16
static int M[N+1], off[N+1], ndiv[N+1], divs[N+1][32];
static int *x[R], *S[R]; static long long Ec[R];
static int *bx; static long long bestE, lastsaved=1000000000LL;
static double urand(){ return (double)rand()/((double)RAND_MAX+1.0); }

static void setup(){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]; }
    int sz=off[N]+M[N]+1;
    for(int r=0;r<R;r++){ S[r]=malloc(sizeof(int)*sz); x[r]=malloc(sizeof(int)*(N+1)); }
    for(int i=1;i<=N;i++) ndiv[i]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
    bx=malloc(sizeof(int)*(N+1));
}
static long long fullcost(int *xx,int *SS){
    long long t=0;
    for(int d=1;d<=N;d++){ int s=0;
        for(int m=1;m<=M[d];m++){ s+=xx[m*d]; SS[off[d]+m-1]=s; t+=(long long)s*s; } }
    return t;
}
static long long dcost(int *xx,int *SS,int i){
    int delta=-2*xx[i]; long long tot=0;
    for(int k=0;k<ndiv[i];k++){
        int d=divs[i][k], j=i/d, Md=M[d], T=0;
        for(int m=j;m<=Md;m++) T+=SS[off[d]+m-1];
        int cnt=Md-j+1;
        tot += 2*(long long)delta*T + (long long)delta*delta*cnt;
    }
    return tot;
}
static void apply(int *xx,int *SS,int i){
    int delta=-2*xx[i]; xx[i]=-xx[i];
    for(int k=0;k<ndiv[i];k++){ int d=divs[i][k], j=i/d, Md=M[d];
        for(int m=j;m<=Md;m++) SS[off[d]+m-1]+=delta; }
}
static void save(const char*path){
    FILE*f=fopen(path,"w");
    for(int i=1;i<=N;i++) fputc(bx[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    setup();
    unsigned seed=argc>1?atoi(argv[1]):1; srand(seed);
    long long sweeps=argc>2?atoll(argv[2]):20000;
    double T0=argc>3?atof(argv[3]):8.0, T1=argc>4?atof(argv[4]):0.05;
    const char*init=argc>5?argv[5]:"";
    for(int r=0;r<R;r++){
        if(strlen(init)){ FILE*f=fopen(init,"r"); char c; int i=1;
            while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[r][i]=1;i++;} else if(c=='-'){x[r][i]=-1;i++;} }
            fclose(f); }
        else for(int i=1;i<=N;i++) x[r][i]=(rand()&1)?1:-1;
    }
    for(int r=0;r<R;r++){ Ec[r]=fullcost(x[r],S[r]); }
    bestE=Ec[0]; memcpy(bx,x[0],sizeof(int)*(N+1));
    for(int r=1;r<R;r++) if(Ec[r]<bestE){ bestE=Ec[r]; memcpy(bx,x[r],sizeof(int)*(N+1)); }
    double Tr[R];
    for(int r=0;r<R;r++) Tr[r]=T0*pow(T1/T0,(double)r/(R-1));
    for(long long sw=0; sw<sweeps; sw++){
        for(int r=0;r<R;r++){
            for(int c=0;c<N;c++){
                int i=1+rand()%N;
                long long dc=dcost(x[r],S[r],i);
                if(dc<=0||urand()<exp(-(double)dc/Tr[r])){
                    apply(x[r],S[r],i); Ec[r]+=dc;
                    if(Ec[r]<bestE){ bestE=Ec[r]; memcpy(bx,x[r],sizeof(int)*(N+1)); }
                }
            }
        }
        for(int r=0;r+1<R;r++){
            double beta1=1.0/Tr[r], beta2=1.0/Tr[r+1];
            double arg=(beta1-beta2)*((double)Ec[r]-(double)Ec[r+1]);
            if(arg>0 || urand()<exp(arg)){
                int*t=x[r];x[r]=x[r+1];x[r+1]=t;
                t=S[r];S[r]=S[r+1];S[r+1]=t;
                long long e=Ec[r];Ec[r]=Ec[r+1];Ec[r+1]=e;
            }
        }
        if((sw%250)==0){ if(bestE<lastsaved){ lastsaved=bestE; save(getenv("OUT")?getenv("OUT"):"sol_pt.txt"); } fprintf(stderr,"sw=%lld best=%lld\n",sw,bestE); fflush(stderr); }
    }
    if(bestE<lastsaved) save(getenv("OUT")?getenv("OUT"):"sol_pt.txt");
    printf("BEST %lld score %lld\n",bestE,1000000000LL/bestE);
    return 0;
}

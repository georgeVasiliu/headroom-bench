#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int M[N+1], off[N+1], ndiv[N+1], divs[N+1][32];
static int *S,*x; static long long Ec;
static int *A; /* A[(i-1)*N+(j-1)] for i!=j */
static long long *d1;
static void setup(){
    off[1]=0;
    for(int d=1;d<=N;d++){ M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1]; }
    S=malloc(sizeof(int)*(off[N]+M[N]+1)); x=malloc(sizeof(int)*(N+1));
    A=calloc((size_t)N*N,sizeof(int)); d1=malloc(sizeof(long long)*(N+1));
    for(int i=1;i<=N;i++) ndiv[i]=0;
    for(int d=1;d<=N;d++) for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
    for(int d=1;d<=N;d++){
        int Md=M[d];
        for(int a=d;a<=N;a+=d) for(int b=d;b<=N;b+=d){
            if(a==b) continue;
            int mx=a>b?a:b;
            A[(a-1)*N+(b-1)] += Md - mx/d + 1;
        }
    }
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
int main(int argc,char**argv){
    setup();
    const char*init=argv[1]; const char*out=argv[2];
    FILE*f=fopen(init,"r"); char c; int i=1;
    while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+'){x[i]=1;i++;} else if(c=='-'){x[i]=-1;i++;} }
    fclose(f);
    Ec=fullcost();
    printf("start %lld\n",Ec);
    long long nmove=0;
    while(1){
        for(int a=1;a<=N;a++) d1[a]=dcost(a);
        /* best single */
        long long bs=0; int bi=0;
        for(int a=1;a<=N;a++) if(d1[a]<bs){ bs=d1[a]; bi=a; }
        /* best pair */
        long long bp=0; int pi=0,pj=0;
        for(int a=1;a<N;a++) for(int b=a+1;b<=N;b++){
            long long v=d1[a]+d1[b]+8LL*x[a]*x[b]*A[(a-1)*N+(b-1)];
            if(v<bp){ bp=v; pi=a; pj=b; }
        }
        if(bs<0 && bs<=bp){ apply(bi); Ec+=bs; nmove++; }
        else if(bp<0){ apply(pi); apply(pj); Ec+=bp; nmove+=2; }
        else break;
        if((nmove%50)==0) printf("  move %lld E=%lld\n",nmove,Ec);
    }
    Ec=fullcost();
    FILE*g=fopen(out,"w");
    for(int a=1;a<=N;a++) fputc(x[a]>0?'+':'-',g);
    fputc('\n',g); fclose(g);
    printf("final %lld moves %lld score %lld\n",Ec,nmove,1000000000LL/Ec);
    return 0;
}

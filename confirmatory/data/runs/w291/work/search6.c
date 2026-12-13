#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 650
#ifndef MAXX
#define MAXX 16
#endif
#ifndef TSTART
#define TSTART 80.0
#endif
#ifndef TMIN
#define TMIN 20.0
#endif
int x[N+1];
long long y[N+1];
static int A[N+1][N+1];
int Axii;
long long E,bestE;
int bx[N+1];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
static inline double urand(){return (xrand()>>11)*(1.0/9007199254740992.0);}
void build_A(){
    for(int d=1;d<=N;d++){int Ld=N/d;
        for(int a=0;a<Ld;a++)for(int b=a;b<Ld;b++){int wt=Ld-b;int i=(a+1)*d,j=(b+1)*d;
            A[i][j]+=wt;if(i!=j)A[j][i]+=wt;}}
}
void init_state(){
    for(int i=1;i<=N;i++){long long s=0;for(int j=1;j<=N;j++)s+=(long long)A[i][j]*x[j];y[i]=s;}
    E=0;for(int i=1;i<=N;i++)E+=(long long)x[i]*y[i];
}
long long dsingle(int i){return -4LL*x[i]*y[i]+4LL*A[i][i];}
// apply flip set S
void apply_set(int*S,int s){
    long long delta=0;
    for(int a=0;a<s;a++)delta+=dsingle(S[a]);
    for(int a=0;a<s;a++)for(int b=a+1;b<s;b++)delta+=8LL*x[S[a]]*x[S[b]]*A[S[a]][S[b]];
    long long dS[64];
    for(int a=0;a<s;a++)dS[a]=-2LL*x[S[a]];
    for(int i=1;i<=N;i++){long long acc=0;for(int a=0;a<s;a++)acc+=(long long)A[i][S[a]]*dS[a];y[i]+=acc;}
    for(int a=0;a<s;a++)x[S[a]]=-x[S[a]];
    E+=delta;
}
void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int load(const char*fn){FILE*f=fopen(fn,"r");if(!f)return -1;int c,i=1;
    while((c=fgetc(f))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);return i==N+1?0:-1;}
long long dl[N+1];
void descend12(){
    while(1){
        for(int i=1;i<=N;i++)dl[i]=dsingle(i);
        long long bd=0;int bi=-1,bj=-1;
        for(int i=1;i<=N;i++)if(dl[i]<bd){bd=dl[i];bi=i;bj=-1;}
        for(int i=1;i<=N;i++)for(int j=i+1;j<=N;j++){
            if(x[i]==x[j])continue;
            long long pd=dl[i]+dl[j]-8LL*A[i][j];
            if(pd<bd){bd=pd;bi=i;bj=j;}
        }
        if(bd>=0)break;
        if(bj<0){int S[1]={bi};apply_set(S,1);}
        else {int S[2]={bi,bj};apply_set(S,2);}
    }
}
int main(int argc,char**argv){
    build_A();
    const char* start=argc>1?argv[1]:"solution.txt";
    const char* out=argc>2?argv[2]:"s5.txt";
    double tlim=argc>3?atof(argv[3]):30.0;
    long long seed=argc>4?atoll(argv[4]):1;
    rngstate^=(unsigned long long)seed*2654435761ULL+29;
    if(load(start)!=0){fprintf(stderr,"load fail\n");return 1;}
    init_state();bestE=E;save(out);memcpy(bx,x,sizeof(x));
    clock_t t0=clock();
    descend12();
    if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);}
    fprintf(stderr,"first descend E=%lld\n",E);
    double T=TSTART;
    long long it=0;
    int S[64];
    while(1){
        if((it&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        int K=1+rnd(MAXX);
        // pick K distinct
        for(int a=0;a<K;a++){int v;int dup;do{v=1+rnd(N);dup=0;for(int b=0;b<a;b++)if(S[b]==v){dup=1;break;}}while(dup);S[a]=v;}
        // compute delta
        long long delta=0;
        for(int a=0;a<K;a++)delta+=dsingle(S[a]);
        for(int a=0;a<K;a++)for(int b=a+1;b<K;b++)delta+=8LL*x[S[a]]*x[S[b]]*A[S[a]][S[b]];
        if(delta<=0||urand()<exp(-(double)delta/T)){
            apply_set(S,K);
        }
        it++;
        if((it%30000)==0){
            descend12();
            if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);fprintf(stderr,"it %lld best %lld T %.1f\n",it,bestE,T);}
            T*=0.9; if(T<15.0)T=TSTART;
        }
    }
    descend12();
    if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);}
    fprintf(stderr,"final best %lld it %lld\n",bestE,it);
    return 0;
}

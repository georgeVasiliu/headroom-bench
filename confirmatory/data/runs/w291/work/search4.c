#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 650
#define MAXE 20000
int x[N+1];
int L[N+1], off[N+1];
int P[MAXE], Suf[MAXE];
long long E, bestE;
int divs[N+1][40], ndiv[N+1];
int bx[N+1];
static int A[N+1][N+1];
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
void build_divs(){for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}}
void build_A(){
    for(int d=1;d<=N;d++){int Ld=N/d;
        for(int a=0;a<Ld;a++)for(int b=a;b<Ld;b++){int wt=Ld-b;int i=(a+1)*d,j=(b+1)*d;
            A[i][j]+=wt; if(i!=j)A[j][i]+=wt;}}
}
void init_from_x(){
    int idx=0;for(int d=1;d<=N;d++){L[d]=N/d;off[d]=idx;idx+=L[d];}
    E=0;
    for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=L[d];m++){t+=x[m*d];P[off[d]+m-1]=t;}
        long long s=0;for(int m=L[d];m>=1;m--){s+=P[off[d]+m-1];Suf[off[d]+m-1]=(int)s;}
        for(int m=1;m<=L[d];m++)E+=(long long)P[off[d]+m-1]*P[off[d]+m-1];}
}
long long delta_flip(int i){long long dl=0,dd=-2LL*x[i];
    for(int k=0;k<ndiv[i];k++){int d=divs[i][k];int m0=i/d;dl+=2*dd*Suf[off[d]+m0-1]+dd*dd*(L[d]-m0+1);}
    return dl;}
void apply_flip(int i){long long dd=-2LL*x[i];x[i]=-x[i];
    for(int k=0;k<ndiv[i];k++){int d=divs[i][k];int m0=i/d;int Ld=L[d];int base=off[d];
        for(int m=m0;m<=Ld;m++)P[base+m-1]+=(int)dd;
        long long s=0;for(int m=Ld;m>=1;m--){s+=P[base+m-1];Suf[base+m-1]=(int)s;}}}
void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int load(const char*fn){FILE*f=fopen(fn,"r");if(!f)return -1;int c,i=1;
    while((c=fgetc(f))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);return i==N+1?0:-1;}
long long dl[N+1];
// descend using best 1-flip or 2-flip, returns whether improved
int descend12(){
    int any=0;
    while(1){
        for(int i=1;i<=N;i++)dl[i]=delta_flip(i);
        long long bd=0;int bi=-1,bj=-1;
        for(int i=1;i<=N;i++) if(dl[i]<bd){bd=dl[i];bi=i;bj=-1;}
        for(int i=1;i<=N;i++){
            if(x[i]>0) continue; // only i with x_i<0 pair with x_j>0 (opposite); to avoid double, i negative j positive
            for(int j=1;j<=N;j++){
                if(i==j||x[j]>0) continue;
                // x_i<0, x_j<0 => same sign -> interaction positive, skip
            }
        }
        // proper pair scan: opposite signs
        for(int i=1;i<=N;i++){
            for(int j=i+1;j<=N;j++){
                if(x[i]*x[j]>0) continue;
                long long pd=dl[i]+dl[j]-8LL*A[i][j];
                if(pd<bd){bd=pd;bi=i;bj=j;}
            }
        }
        if(bd>=0) break;
        E+=bd;
        if(bj<0) apply_flip(bi);
        else {apply_flip(bi);apply_flip(bj);}
        any=1;
    }
    return any;
}
int main(int argc,char**argv){
    build_divs();build_A();
    const char* start=argc>1?argv[1]:"solution.txt";
    const char* out=argc>2?argv[2]:"s4.txt";
    double tlim=argc>3?atof(argv[3]):30.0;
    long long seed=argc>4?atoll(argv[4]):1;
    rngstate^=(unsigned long long)seed*2654435761ULL+13;
    if(load(start)!=0){fprintf(stderr,"load fail\n");return 1;}
    init_from_x(); bestE=E; save(out); memcpy(bx,x,sizeof(x));
    clock_t t0=clock();
    descend12();
    if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);}
    fprintf(stderr,"after first descend12 E=%lld\n",E);
    long long rounds=0,lastimp=0;
    while(1){
        if((rounds&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        // perturb from current
        int k=1+rnd(8);
        for(int q=0;q<k;q++){int ii=1+rnd(N);E+=delta_flip(ii);apply_flip(ii);}
        descend12();
        rounds++;
        if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);lastimp=rounds;
            fprintf(stderr,"round %lld best %lld\n",rounds,bestE);}
        if(rounds-lastimp>300){ // restart from best with bigger kick
            memcpy(x,bx,sizeof(x));init_from_x();
            int kk=5+rnd(20);for(int q=0;q<kk;q++){int ii=1+rnd(N);E+=delta_flip(ii);apply_flip(ii);}
            descend12();
            if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);}
            lastimp=rounds;
        }
    }
    fprintf(stderr,"final best %lld rounds %lld\n",bestE,rounds);
    return 0;
}

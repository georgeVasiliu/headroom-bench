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
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
void build_divs(){for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}}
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
int main(int argc,char**argv){
    build_divs();
    const char* start=argc>1?argv[1]:"solution.txt";
    const char* out=argc>2?argv[2]:"tabu.txt";
    double tlim=argc>3?atof(argv[3]):30.0;
    long long seed=argc>4?atoll(argv[4]):1;
    rngstate^=(unsigned long long)seed*2654435761ULL+7;
    if(load(start)!=0){fprintf(stderr,"load fail\n");return 1;}
    init_from_x(); bestE=E; save(out); memcpy(bx,x,sizeof(x));
    clock_t t0=clock();
    int tabu[N+1]; for(int i=0;i<=N;i++)tabu[i]=0;
    long long iter=0, lastimp=0;
    int tenure=12;
    while(1){
        if((iter&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
        long long bd=0;int bi=-1;
        // choose best non-tabu (aspiration: if E+dl<bestE allow)
        long long bd_tabu=0;int bi_tabu=-1;
        for(int i=1;i<=N;i++){
            long long dl=delta_flip(i);
            if(tabu[i]>iter){
                if(E+dl<bestE){ if(bi<0||dl<bd){bd=dl;bi=i;} }
                else { if(bi_tabu<0||dl<bd_tabu){bd_tabu=dl;bi_tabu=i;} }
            } else {
                if(bi<0||dl<bd){bd=dl;bi=i;}
            }
        }
        if(bi<0){bi=bi_tabu;bd=bd_tabu;}
        if(bi<0){ // all tabu
            bi=1+rnd(N); bd=delta_flip(bi);
        }
        E+=bd; apply_flip(bi);
        tabu[bi]=iter+tenure+rnd(8);
        iter++;
        if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));save(out);lastimp=iter;
            fprintf(stderr,"iter %lld best %lld\n",iter,bestE);}
        if(iter-lastimp>200000){ // restart from best + kick
            memcpy(x,bx,sizeof(x)); init_from_x();
            int k=3+rnd(10); for(int q=0;q<k;q++){int ii=1+rnd(N);E+=delta_flip(ii);apply_flip(ii);}
            for(int i=0;i<=N;i++)tabu[i]=0;
            lastimp=iter; tenure=8+rnd(10);
        }
    }
    fprintf(stderr,"final best %lld iter %lld\n",bestE,iter);
    return 0;
}

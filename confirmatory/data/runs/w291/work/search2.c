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
const char* outfile;

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){rngstate^=rngstate<<13;rngstate^=rngstate>>7;rngstate^=rngstate<<17;return rngstate;}
static inline int rnd(int m){return (int)(xrand()%(unsigned)m);}
static inline double urand(){return (xrand()>>11)*(1.0/9007199254740992.0);}

void build_divs(){for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++)if(i%d==0)divs[i][ndiv[i]++]=d;}}
void init_from_x(){
    int idx=0; for(int d=1;d<=N;d++){L[d]=N/d;off[d]=idx;idx+=L[d];}
    E=0;
    for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=L[d];m++){t+=x[m*d];P[off[d]+m-1]=t;}
        long long s=0;for(int m=L[d];m>=1;m--){s+=P[off[d]+m-1];Suf[off[d]+m-1]=(int)s;}
        for(int m=1;m<=L[d];m++){E+=(long long)P[off[d]+m-1]*P[off[d]+m-1];}}
}
long long delta_flip(int i){
    long long dl=0,dd=-2LL*x[i];
    for(int k=0;k<ndiv[i];k++){int d=divs[i][k];int m0=i/d;int idx=off[d]+m0-1;
        dl+=2*dd*Suf[idx]+dd*dd*(L[d]-m0+1);}
    return dl;
}
void apply_flip(int i){
    long long dd=-2LL*x[i];x[i]=-x[i];
    for(int k=0;k<ndiv[i];k++){int d=divs[i][k];int m0=i/d;int Ld=L[d];int base=off[d];
        for(int m=m0;m<=Ld;m++)P[base+m-1]+=(int)dd;
        long long s=0;for(int m=Ld;m>=1;m--){s+=P[base+m-1];Suf[base+m-1]=(int)s;}}
}
void save(const char*fn){FILE*f=fopen(fn,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int load(const char*fn){FILE*f=fopen(fn,"r");if(!f)return -1;int c,i=1;
    while((c=fgetc(f))!=EOF&&i<=N){if(c=='+')x[i++]=1;else if(c=='-')x[i++]=-1;}fclose(f);return i==N+1?0:-1;}

// pair delta: flip i and j simultaneously
long long delta_pair(int i,int j){
    if(i==j) return delta_flip(i);
    long long di=-2LL*x[i], dj=-2LL*x[j];
    long long tot=0;
    // union of divisors: iterate divisors of i, mark; then divisors of j not in i
    int ui[40],ni=0, uj[40],nj=0;
    for(int k=0;k<ndiv[i];k++) ui[ni++]=divs[i][k];
    for(int k=0;k<ndiv[j];k++){int d=divs[j][k];int found=0;for(int t=0;t<ni;t++)if(ui[t]==d){found=1;break;}if(!found)uj[nj++]=d;}
    for(int t=0;t<ni;t++){int d=ui[t];int m0i=i/d;int base=off[d];int Ld=L[d];
        int m0j=(j%d==0)?j/d:Ld+1;
        int lo = m0i<m0j?m0i:m0j; // from lo on both shifts active
        // region [m0i, m0j) shift di ; region [m0j, Ld] shift di+dj  (if m0j<=Ld)
        for(int m=m0i;m<m0j&&m<=Ld;m++){long long s=di;tot+=2*s*P[base+m-1]+s*s;}
        if(m0j<=Ld)for(int m=(m0j>m0i?m0j:m0i);m<=Ld;m++){long long s=di+dj;tot+=2*s*P[base+m-1]+s*s;}
        (void)lo;
    }
    for(int t=0;t<nj;t++){int d=uj[t];int m0j=j/d;int base=off[d];int Ld=L[d];
        for(int m=m0j;m<=Ld;m++){long long s=dj;tot+=2*s*P[base+m-1]+s*s;}}
    return tot;
}
void apply_pair(int i,int j){ if(i==j){apply_flip(i);return;} apply_flip(i); apply_flip(j);}

void descend(){
    while(1){long long bd=0;int bi=-1;
        for(int i=1;i<=N;i++){long long dl=delta_flip(i);if(dl<bd){bd=dl;bi=i;}}
        if(bi<0)break;E+=bd;apply_flip(bi);}
}

int main(int argc,char**argv){
    build_divs();
    const char* start=argc>1?argv[1]:"best.txt";
    outfile=argc>2?argv[2]:"best2.txt";
    double tlim=argc>3?atof(argv[3]):30.0;
    long long seed=argc>4?atoll(argv[4]):12345;
    rngstate^=(unsigned long long)seed*2654435761ULL+1;
    if(load(start)!=0){fprintf(stderr,"load fail\n");return 1;}
    init_from_x();
    bestE=E; save(outfile);
    clock_t t0=clock();
    double T=40.0;
    long long it=0, sincebest=0;
    long long block=20000;
    while(1){
        if((it&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break; }
        // SA proposal
        int i=1+rnd(N);
        long long dl=delta_flip(i);
        int acc=0;
        if(dl<=0)acc=1; else if(urand()<exp(-(double)dl/T))acc=1;
        if(acc){E+=dl;apply_flip(i);}
        it++; sincebest++;
        if((it%block)==0){
            // descend to local min
            descend();
            if(E<bestE){bestE=E;save(outfile);fprintf(stderr,"it %lld best %lld T %.1f\n",it,bestE,T);sincebest=0;}
            // reheat cycle
            T*=0.97;
            if(T<2.0)T=40.0;
        }
        if(sincebest>400000){ // perturb from best
            // reload best? we don't store best x separately; approximate: big kick
            int k=1+rnd(10); for(int q=0;q<k;q++){int ii=1+rnd(N);E+=delta_flip(ii);apply_flip(ii);}
            sincebest=0; T=40.0;
        }
    }
    descend();
    if(E<bestE){bestE=E;save(outfile);}
    fprintf(stderr,"final best %lld iters %lld\n",bestE,it);
    return 0;
}

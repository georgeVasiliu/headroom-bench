#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
#define MAXE 20000

int x[N+1];
int L[N+1], off[N+1];
int P[MAXE], Suf[MAXE];
long long E;
int divs[N+1][40], ndiv[N+1];

static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xrand(){
    rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;
}
static inline int rnd(int m){ return (int)(xrand()%(unsigned)m); }

void build_divs(){
    for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d;}
}
void init_from_x(){
    int idx=0;
    for(int d=1;d<=N;d++){L[d]=N/d;off[d]=idx;idx+=L[d];}
    E=0;
    for(int d=1;d<=N;d++){
        int t=0;
        for(int m=1;m<=L[d];m++){t+=x[m*d];P[off[d]+m-1]=t;}
        long long s=0;
        for(int m=L[d];m>=1;m--){s+=P[off[d]+m-1];Suf[off[d]+m-1]=(int)s;}
        for(int m=1;m<=L[d];m++){E+=(long long)P[off[d]+m-1]*P[off[d]+m-1];}
    }
}
long long delta_flip(int i){
    long long dl=0; long long dd=-2LL*x[i];
    for(int k=0;k<ndiv[i];k++){
        int d=divs[i][k]; int m0=i/d; int idx=off[d]+m0-1;
        long long s=Suf[idx]; int cnt=L[d]-m0+1;
        dl += 2*dd*s + dd*dd*cnt;
    }
    return dl;
}
void apply_flip(int i){
    long long dd=-2LL*x[i]; x[i]=-x[i];
    for(int k=0;k<ndiv[i];k++){
        int d=divs[i][k]; int m0=i/d; int Ld=L[d]; int base=off[d];
        for(int m=m0;m<=Ld;m++) P[base+m-1]+=(int)dd;
        long long s=0;
        for(int m=Ld;m>=1;m--){s+=P[base+m-1];Suf[base+m-1]=(int)s;}
    }
}
void save(const char* fn){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int load(const char*fn){
    FILE*f=fopen(fn,"r"); if(!f) return -1;
    int c,i=1;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){x[i++]=1;} else if(c=='-'){x[i++]=-1;} }
    fclose(f); return i==N+1?0:-1;
}

int main(int argc,char**argv){
    build_divs();
    const char* start=argc>1?argv[1]:"start.txt";
    const char* out=argc>2?argv[2]:"best.txt";
    long long iters=argc>3?atoll(argv[3]):2000000;
    if(load(start)!=0){fprintf(stderr,"load fail\n");return 1;}
    init_from_x();
    long long bestE=E;
    save(out);
    fprintf(stderr,"start E=%lld\n",E);
    // Iterated local search
    for(long long it=0; it<iters; it++){
        // perturb: flip k random bits
        int k=1+rnd(6);
        for(int j=0;j<k;j++){ int i=1+rnd(N); E+=delta_flip(i); apply_flip(i);}
        // descend
        while(1){
            long long bd=0; int bi=-1;
            for(int i=1;i<=N;i++){ long long dl=delta_flip(i); if(dl<bd){bd=dl;bi=i;} }
            if(bi<0) break;
            E+=bd; apply_flip(bi);
        }
        if(E<bestE){ bestE=E; save(out); fprintf(stderr,"it %lld best E=%lld\n",it,bestE);}
    }
    fprintf(stderr,"final best E=%lld\n",bestE);
    return 0;
}

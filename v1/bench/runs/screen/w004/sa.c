#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1], bx[N+1];
static int S[N+1][N+1]; /* S[d][m] */
static int ndiv[N+1], divs[N+1][40];
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static long build(void){
    long E=0;
    for(int d=1;d<=N;d++){int t=0;for(int m=1;m*d<=N;m++){t+=x[m*d];S[d][m]=t;E+=(long)t*t;}}
    return E;
}
static inline long delta(int i){
    long s=0; int xi=x[i];
    for(int k=0;k<ndiv[i];k++){int d=divs[i][k]; int M=N/d; int *p=S[d];
        long t=0; for(int m=i/d;m<=M;m++) t+=p[m];
        s+= (M-i/d+1) - xi*t; }
    return 4*s;
}
static inline void flip(int i){
    int xi=x[i];
    for(int k=0;k<ndiv[i];k++){int d=divs[i][k]; int M=N/d; int *p=S[d];
        for(int m=i/d;m<=M;m++) p[m]-=2*xi; }
    x[i]=-xi;
}
static long fileE(const char*fn,int*out){
    FILE*f=fopen(fn,"r"); if(!f) return -1; int c,n=0; int tmp[N+1];
    while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) tmp[++n]=(c=='+')?1:-1; else n++; } }
    fclose(f); if(n!=N) return -1;
    long E=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=tmp[i];E+=(long)t*t;}}
    if(out) memcpy(out,tmp,sizeof(tmp));
    return E;
}
static void save(const char*fn,int*v){
    FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(v[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    double secs=atof(argv[1]); rs=strtoull(argv[2],0,10)*2654435761ULL+88172645463325252ULL;
    double T0=atof(argv[3]), T1=atof(argv[4]); long steps=atol(argv[5]); int init=atoi(argv[6]);
    const char*sol=argv[7];
    for(int i=1;i<=N;i++){ndiv[i]=0;for(int d=1;d<=i;d++) if(i%d==0) divs[i][ndiv[i]++]=d;}
    long bestE=fileE(sol,bx); if(bestE<0) bestE=1L<<60;
    printf("start file E=%ld\n",bestE);
    clock_t c0=clock(); int run=0;
    while((double)(clock()-c0)/CLOCKS_PER_SEC<secs){
        if(init==0){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
        else if(init==1){ /* mult mod 3 */ for(int i=1;i<=N;i++){int j=i;while(j%3==0)j/=3; x[i]=(j%3==1)?1:-1;} }
        else { memcpy(x,bx,sizeof(x)); }
        long E=build(); long rb=E;
        double lr=log(T1/T0);
        for(long s=0;s<steps;s++){
            double T=T0*exp(lr*(double)s/steps);
            /* inner block of 256 at same T */
            for(int q=0;q<256;q++){
                int i=1+(int)(rnd()%N);
                long dE=delta(i);
                if(dE<=0 || urand()<exp(-dE/T)){ flip(i); E+=dE; if(E<rb) rb=E; }
            }
            if((s&1023)==0 && (double)(clock()-c0)/CLOCKS_PER_SEC>=secs) break;
        }
        /* greedy descent */
        int imp=1; while(imp){imp=0; for(int i=1;i<=N;i++){long dE=delta(i); if(dE<0){flip(i);E+=dE;imp=1;}}}
        printf("run %d final E=%ld (min seen %ld) t=%.1f\n",run,E,rb,(double)(clock()-c0)/CLOCKS_PER_SEC);
        if(E<bestE){ bestE=E; memcpy(bx,x,sizeof(x)); save(sol,bx); printf("saved E=%ld\n",E); }
        fflush(stdout);
        run++;
    }
    printf("best E=%ld\n",bestE);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int kd[N+1];
static int x[N+1];
static long long g[N+1];
static int Aii[N+1];
static int ndiv[N+1];
static int divs[N+1][32];
static int gcdtab[N+1][N+1];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){ int a=0;
        for(int q=0;q<ndiv[i];q++){ int d=divs[i][q]; a += kd[d]-i/d+1; }
        Aii[i]=a; }
    for(int i=1;i<=N;i++) for(int j=i;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} gcdtab[i][j]=a; gcdtab[j][i]=a;
    }
}
static void calcg(void){
    for(int i=1;i<=N;i++) g[i]=0;
    static long long Ss[N+2],T[N+2];
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; Ss[m]=s; }
        T[k+1]=0; for(int m=k;m>=1;m--) T[m]=T[m+1]+Ss[m];
        for(int m=1;m<=k;m++) g[m*d]+=T[m];
    }
}
static long long calcE(void){
    long long e=0;
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; e+=(long long)s*s; } }
    return e;
}
static inline void flip(int i){
    int dl=-2*x[i];
    x[i]=-x[i];
    for(int q=0;q<ndiv[i];q++){
        int d=divs[i][q], k=kd[d], mi=i/d;
        int c1=k-mi+1;
        for(int j=d;j<=i;j+=d) g[j]+= (long long)dl*c1;
        for(int mj=mi+1;mj<=k;mj++) g[mj*d]+= (long long)dl*(k-mj+1);
    }
}
static inline long long Aij(int i,int j){
    int gg=gcdtab[i][j]; int mx = i>j?i:j; long long s=0;
    int *D=divs[gg]; int nd=ndiv[gg];
    for(int q=0;q<nd;q++){ int d=D[q]; s += kd[d]-mx/d+1; }
    return s;
}
static void writex(const char*fn,const int*v){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(v[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void readx(const char*fn,int*v){
    FILE*f=fopen(fn,"r"); int i=1,c;
    if(!f) return;
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){v[i++]=1;} else if(c=='-'){v[i++]=-1;} }
    fclose(f);
}
/* first-improvement single flip descent; returns change in E (<=0) */
static long long descent1(long long *Ep){
    long long E=*Ep; int any=1; long long tot=0;
    while(any){
        any=0;
        for(int i=1;i<=N;i++){
            long long d=-4LL*x[i]*g[i]+4LL*Aii[i];
            if(d<0){ flip(i); E+=d; any=1; }
        }
    }
    tot=E-*Ep; *Ep=E; return tot;
}
/* pair descent, first improvement, restart scanning after each move */
static long long descent2(long long *Ep,long long maxpasses){
    long long E=*Ep; long long start=E;
    for(long long pass=0;pass<maxpasses;pass++){
        int improved=0;
        for(int i=1;i<=N;i++){
            long long di=-4LL*x[i]*g[i]+4LL*Aii[i];
            for(int j=i+1;j<=N;j++){
                long long dj=-4LL*x[j]*g[j]+4LL*Aii[j];
                long long d=di+dj+8LL*x[i]*x[j]*Aij(i,j);
                if(d<0){ flip(i); flip(j); E+=d; improved=1;
                         di=-4LL*x[i]*g[i]+4LL*Aii[i]; }
            }
        }
        if(!improved) break;
    }
    *Ep=E; return E-start;
}
static void polish(long long *Ep){
    long long a;
    do{ a=0; a+=descent1(Ep); a+=descent2(Ep,100); }while(a<0);
}

int main(int argc,char**argv){
    setup();
    double tlimit = argc>1? atof(argv[1]) : 20;
    int tb = argc>2? atoi(argv[2]) : 4;
    int tr = argc>3? atoi(argv[3]) : 20;
    const char*out = argc>4? argv[4] : "b3.txt";
    rs ^= (unsigned long long)(argc>5?atoll(argv[5]):7)*2654435761ULL+99;
    const char*init = argc>6? argv[6] : "";
    long long tabuiters = argc>7? atoll(argv[7]) : 30000;

    static long long tabu[N+1];
    int bestx[N+1]; long long bestE=(long long)4e18;
    int curx[N+1]; long long curE=(long long)4e18;
    double T = argc>8? atof(argv[8]) : 150.0;
    if(init[0]){ for(int i=1;i<=N;i++) x[i]=1; readx(init,x); calcg(); bestE=calcE();
                 memcpy(bestx,x,sizeof(x)); }
    else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    if(bestE==(long long)4e18){ calcg(); bestE=calcE(); memcpy(bestx,x,sizeof(x)); }
    writex(out,bestx);
    clock_t t0=clock();
    long long round=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
        round++;
        if(round%400==0){ memcpy(curx,bestx,sizeof(bestx)); curE=bestE; }
        /* start from cur with kick (or random on first round) */
        if(round==1 && !init[0]){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
        else {
            memcpy(x,curx,sizeof(x));
            int np = 3 + (int)(rnd()%(N/8));
            for(int q=0;q<np;q++){ int i=1+(int)(rnd()%N); x[i]=-x[i]; }
        }
        calcg(); long long E=calcE();
        /* tabu phase */
        for(int i=1;i<=N;i++) tabu[i]=0;
        long long lbE=E; int lbx[N+1]; memcpy(lbx,x,sizeof(x));
        for(long long it=1;it<=tabuiters;it++){
            int bi=-1; long long bd=0;
            for(int i=1;i<=N;i++){
                long long dE=-4LL*x[i]*g[i]+4LL*Aii[i];
                if(tabu[i]>it && !(E+dE<lbE)) continue;
                if(bi<0||dE<bd){ bi=i; bd=dE; }
            }
            if(bi<0){ for(int i=1;i<=N;i++) tabu[i]=0; continue; }
            flip(bi); E+=bd;
            tabu[bi]=it+tb+(long long)(rnd()%tr);
            if(E<lbE){ lbE=E; memcpy(lbx,x,sizeof(x)); }
        }
        /* polish from tabu best */
        memcpy(x,lbx,sizeof(x)); calcg(); E=calcE();
        polish(&E);
        if(E<bestE){
            bestE=E; memcpy(bestx,x,sizeof(x)); writex(out,bestx);
            fprintf(stderr,"round %lld E=%lld\n",round,bestE);
        }
        if(E<curE + T){ memcpy(curx,x,sizeof(x)); curE=E; }
    }
    printf("BEST %lld\n",bestE);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 650
static int kd[N+1];
static int x[N+1];
static long long g[N+1];
static int Aii[N+1];
static int ndiv[N+1];
static int divs[N+1][32];
static int gcdtab[N+1][N+1];
static long long tlimit_g;

static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){ int a=0;
        for(int q=0;q<ndiv[i];q++){ int d=divs[i][q]; a += kd[d]-i/d+1; }
        Aii[i]=a; }
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} gcdtab[i][j]=a;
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
static long long Aij(int i,int j){
    int gg=gcdtab[i][j]; int mx = i>j?i:j; long long s=0;
    for(int q=0;q<ndiv[gg];q++){ int d=divs[gg][q]; s += kd[d]-mx/d+1; }
    return s;
}
static void readx(const char*fn,int*v){
    FILE*f=fopen(fn,"r"); int i=1,c;
    if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);}
    while((c=fgetc(f))!=EOF && i<=N){ if(c=='+'){v[i++]=1;} else if(c=='-'){v[i++]=-1;} }
    fclose(f);
}
static void writex(const char*fn,const int*v){
    FILE*f=fopen(fn,"w");
    for(int i=1;i<=N;i++) fputc(v[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
    setup();
    const char*in=argv[1]; const char*out=argv[2];
    for(int i=1;i<=N;i++) x[i]=1;
    readx(in,x);
    calcg();
    long long E=calcE();
    fprintf(stderr,"start E=%lld\n",E);
    clock_t t0=clock();
    int improved=1; int passes=0;
    while(improved){
        improved=0; passes++;
        for(int i=1;i<=N;i++){
            long long di=-4LL*x[i]*g[i]+4LL*Aii[i];
            for(int j=i+1;j<=N;j++){
                long long dj=-4LL*x[j]*g[j]+4LL*Aii[j];
                long long d = di+dj+8LL*x[i]*x[j]*Aij(i,j);
                if(d<0){
                    /* apply both flips */
                    flip(i); flip(j); E+=d; improved=1;
                    di=-4LL*x[i]*g[i]+4LL*Aii[i];
                }
            }
        }
        long long Ec=calcE();
        if(Ec!=E){ fprintf(stderr,"MISMATCH %lld vs %lld\n",E,Ec); E=Ec; }
        fprintf(stderr,"pass %d E=%lld\n",passes,E);
    }
    printf("BEST %lld\n",E);
    writex(out,x);
    return 0;
}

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

static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){ int a=0;
        for(int q=0;q<ndiv[i];q++){ int d=divs[i][q]; a += kd[d]-i/d+1; }
        Aii[i]=a; }
    for(int i=1;i<=N;i++) for(int j=i;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} gcdtab[i][j]=a; gcdtab[j][i]=a; }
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
    int dl=-2*x[i]; x[i]=-x[i];
    for(int q=0;q<ndiv[i];q++){
        int d=divs[i][q], k=kd[d], mi=i/d; int c1=k-mi+1;
        for(int j=d;j<=i;j+=d) g[j]+= (long long)dl*c1;
        for(int mj=mi+1;mj<=k;mj++) g[mj*d]+= (long long)dl*(k-mj+1);
    }
}
static inline long long Aij(int i,int j){
    int gg=gcdtab[i][j]; int mx=i>j?i:j; long long s=0;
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
static long long descent1(long long *Ep){
    long long E=*Ep; int any=1;
    while(any){ any=0;
        for(int i=1;i<=N;i++){ long long d=-4LL*x[i]*g[i]+4LL*Aii[i];
            if(d<0){ flip(i); E+=d; any=1; } } }
    *Ep=E; return 0;
}
static long long descent2(long long *Ep){
    long long E=*Ep;
    for(int pass=0;pass<200;pass++){
        int improved=0;
        for(int i=1;i<=N;i++){
            long long di=-4LL*x[i]*g[i]+4LL*Aii[i];
            for(int j=i+1;j<=N;j++){
                long long dj=-4LL*x[j]*g[j]+4LL*Aii[j];
                long long d=di+dj+8LL*x[i]*x[j]*Aij(i,j);
                if(d<0){ flip(i); flip(j); E+=d; improved=1; di=-4LL*x[i]*g[i]+4LL*Aii[i]; }
            }
        }
        if(!improved) break;
    }
    *Ep=E; return 0;
}
/* 3-flip descent over candidate list of cheapest single flips */
static int cand[N]; static long long cdel[N];
static int ncand;
static int cmpdel(const void*a,const void*b){
    int ia=*(const int*)a, ib=*(const int*)b;
    long long da=cdel[ia], db=cdel[ib];
    if(da<db) return -1; if(da>db) return 1; return 0;
}
static long long descent3(long long *Ep,int K){
    long long E=*Ep; int improvedtotal=0;
    for(int round=0;round<300;round++){
        /* build candidate list: K smallest single-flip deltas */
        for(int i=1;i<=N;i++){ cand[i-1]=i; cdel[i]=-4LL*x[i]*g[i]+4LL*Aii[i]; }
        qsort(cand,N,sizeof(int),cmpdel);
        ncand=K;
        long long bestd=0; int bi=-1,bj=-1,bk=-1;
        for(int a=0;a<ncand;a++){
            int i=cand[a]; long long di=cdel[i];
            for(int b=a+1;b<ncand;b++){
                int j=cand[b]; long long dj=cdel[j];
                long long dij=di+dj+8LL*x[i]*x[j]*Aij(i,j);
                if(dij>=bestd && bestd!=0) { /* still may improve with k? if dij>=0 skip only if bestd<=0 */ }
                for(int c=b+1;c<ncand;c++){
                    int k=cand[c];
                    long long d=dij+cdel[k]+8LL*(x[i]*x[k]*Aij(i,k)+x[j]*x[k]*Aij(j,k));
                    if(d<bestd){ bestd=d; bi=i; bj=j; bk=k; }
                }
            }
        }
        if(bi<0) break;
        flip(bi); flip(bj); flip(bk); E+=bestd; improvedtotal++;
    }
    *Ep=E; return improvedtotal;
}
static void polish(long long *Ep){
    long long a;
    do{ a=0; descent1(Ep); descent2(Ep); a=descent3(Ep,70); if(a) { descent1(Ep); descent2(Ep);} }while(a);
}
int main(int argc,char**argv){
    setup();
    const char*in=argv[1]; const char*out=argv[2];
    int K = argc>3? atoi(argv[3]) : 70;
    for(int i=1;i<=N;i++) x[i]=1;
    readx(in,x); calcg(); long long E=calcE();
    fprintf(stderr,"start E=%lld\n",E);
    descent1(&E); descent2(&E);
    fprintf(stderr,"after 1+2: E=%lld\n",E);
    for(int it=0;it<50;it++){
        long long a=descent3(&E,K);
        if(!a) break;
        descent1(&E); descent2(&E);
        fprintf(stderr,"iter %d E=%lld\n",it,E);
    }
    long long Ec=calcE();
    fprintf(stderr,"check E=%lld (calc %lld)\n",E,Ec);
    writex(out,x);
    printf("BEST %lld\n",E);
    return 0;
}

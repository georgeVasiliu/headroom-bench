#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int *A, *Aii, *maxArow;
static inline int Aat(int i,int j){return A[i*N+j];}
int Nd[N+1]; static int gmaxA;
void buildA(void){
    A = malloc(sizeof(int)*N*N); Aii=malloc(sizeof(int)*(N+1)); maxArow=malloc(sizeof(int)*(N+1));
    for(int d=1; d<=N; d++) Nd[d] = N/d;
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int gd=a; int s=0;
        for(int d=1; d<=gd; d++) if(gd%d==0){ int mi=i/d,mj=j/d,mx=mi>mj?mi:mj; s+=Nd[d]-mx+1; }
        A[(i-1)*N+(j-1)]=s;
    }
    for(int i=1;i<=N;i++){ Aii[i]=Aat(i-1,i-1); int m=0;
        for(int j=1;j<=N;j++){ if(Aat(i-1,j-1)>m) m=Aat(i-1,j-1); if(Aat(i-1,j-1)>gmaxA) gmaxA=Aat(i-1,j-1);} maxArow[i]=m; }
}
static int x[N+1]; static int g[N+1];
static long long energyOf(int *xx){
    long long E=0;
    for(int i=1;i<=N;i++){ int s=0; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) s+=row[j-1]*xx[j]; g[i]=s; }
    for(int i=1;i<=N;i++) E += (long long)xx[i]*g[i];
    return E;
}
long long energyDirect(int *xx){ long long E=0; for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=xx[i];E+=t*t;} } return E; }
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
int bestx[N+1]; long long bestE=1000000000000LL; const char *outf;
void saveBest(void){ FILE *f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
void loadSeq(const char *fn){ FILE *f=fopen(fn,"r"); if(!f) return; int c,k=1;
    while((c=fgetc(f))!=EOF && k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} } fclose(f); }
static inline void flip(int i){ int c=-2*x[i]; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) g[j]+=c*row[j-1]; x[i]=-x[i]; }
static inline int delta1(int i){ return -4*x[i]*(g[i]-Aii[i]*x[i]); }
long long greedy1(long long E){ int imp=1;
    while(imp){ imp=0; for(int i=1;i<=N;i++){ int d=delta1(i); if(d<0){E+=d;flip(i);imp=1;} } } return E; }
static int d1v[N+1], ord[N+1];
long long greedy2(long long E){
    for(;;){
        int bd=0,bi=-1,bj=-1;
        for(int i=1;i<=N;i++){ d1v[i]=delta1(i); ord[i]=i; }
        for(int i=2;i<=N;i++){ int v=ord[i],dv=d1v[v],k=i-1; while(k>=1&&d1v[ord[k]]>dv){ord[k+1]=ord[k];k--;} ord[k+1]=v; }
        for(int a=1;a<=N;a++){ int i=ord[a],d1i=d1v[i];
            if(2*d1i>=bd+8*maxArow[i]) break;
            int xi=x[i]; int *row=&A[(i-1)*N]; int thr=bd+8*maxArow[i];
            for(int b=a+1;b<=N;b++){ int j=ord[b],s=d1i+d1v[j]; if(s>=thr) break;
                int d=s+8*xi*x[j]*row[j-1]; if(d<bd){bd=d;bi=i;bj=j;} } }
        if(bi<0) return E;
        E+=bd; flip(bi); flip(bj);
    }
}
long long sa(long long E,int sweeps,int T0){
    for(int s=0;s<sweeps;s++){
        int Ti=(int)((double)T0*pow(1.0/(double)(T0>0?T0:1),(double)s/(double)sweeps)+0.5); if(Ti<0)Ti=0;
        for(int k=0;k<N;k++){ int i=1+rndint(N); int d=delta1(i); if(d<=Ti){E+=d;flip(i);} } }
    return E;
}
int main(int argc,char**argv){
    clock_t t0=clock();
    buildA();
    double timelimit=argc>1?atof(argv[1]):60.0;
    if(argc>2) rngs^=(unsigned long long)atoll(argv[2])*2654435761ULL+12345;
    for(int i=0;i<20;i++) rnd64();
    outf=argc>3?argv[3]:"/work/best.txt";
    double chainlen=argc>4?atof(argv[4]):15.0;
    int useg2=argc>5?atoi(argv[5]):1;
    loadSeq(outf);
    bestE=energyOf(x); memcpy(bestx,x,sizeof(int)*(N+1));
    printf("loaded %lld\n",bestE);
    int chain=0;
    while((double)(clock()-t0)/CLOCKS_PER_SEC<timelimit){
        chain++;
        clock_t tc=clock();
        for(int i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1;
        long long E=energyOf(x);
        E=sa(E,3000,1000+rndint(1500));
        E=greedy1(E); if(useg2) E=greedy2(E);
        long long chainBest=E; static int chbest[N+1]; memcpy(chbest,x,sizeof(int)*(N+1));
        int cyc=0;
        while((double)(clock()-tc)/CLOCKS_PER_SEC<chainlen && (double)(clock()-t0)/CLOCKS_PER_SEC<timelimit){
            memcpy(x,chbest,sizeof(int)*(N+1));
            E=energyOf(x);
            E=sa(E,300+rndint(2500),100+rndint(2400));
            E=greedy1(E); if(useg2) E=greedy2(E);
            cyc++;
            if(E<chainBest){ chainBest=E; memcpy(chbest,x,sizeof(int)*(N+1)); }
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest();
                printf("  chain %d cyc %d E=%lld t=%.1f\n",chain,cyc,E,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
        }
        printf("chain %d done: start %lld cyc %d global %lld\n",chain,chainBest,cyc,bestE); fflush(stdout);
    }
    printf("FINAL bestE=%lld direct=%lld t=%.1f\n",bestE,energyDirect(bestx),(double)(clock()-t0)/CLOCKS_PER_SEC);
    saveBest();
    return 0;
}

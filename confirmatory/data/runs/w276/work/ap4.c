#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int *A, *Aii;
static int Nd[N+1];
static inline int Aat(int i,int j){return A[i*N+j];}

void buildA(void){
    A = malloc(sizeof(int)*N*N); Aii=malloc(sizeof(int)*(N+1));
    for(int d=1; d<=N; d++) Nd[d] = N/d;
    for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){
        int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int gd=a;
        int s=0;
        for(int d=1; d<=gd; d++) if(gd%d==0){
            int mi=i/d, mj=j/d; int mx = mi>mj?mi:mj;
            s += Nd[d] - mx + 1;
        }
        A[(i-1)*N+(j-1)]=s;
    }
    for(int i=1;i<=N;i++) Aii[i]=Aat(i-1,i-1);
}
static int x[N+1]; static int g[N+1];
static long long energyOf(int *xx){
    long long E=0;
    for(int i=1;i<=N;i++){ int s=0; int *row=&A[(i-1)*N]; for(int j=1;j<=N;j++) s += row[j-1]*xx[j]; g[i]=s; }
    for(int i=1;i<=N;i++) E += (long long)xx[i]*g[i];
    return E;
}
long long energyDirect(int *xx){
    long long E=0;
    for(int d=1; d<=N; d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=xx[i]; E+=t*t; } }
    return E;
}
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd64(void){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs;}
static inline int rndint(int n){ return (int)(rnd64()%(unsigned long long)n); }
int bestx[N+1]; long long bestE=1000000000000LL; const char *outf;
void saveBest(void){ FILE *f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
void loadSeq(const char *fn){ FILE *f=fopen(fn,"r"); if(!f) return; int c,k=1;
    while((c=fgetc(f))!=EOF && k<=N){ if(c=='+'){x[k++]=1;} else if(c=='-'){x[k++]=-1;} } fclose(f); }
static inline void flip(int i){ int c=-2*x[i]; int *row=&A[(i-1)*N];
    for(int j=1;j<=N;j++) g[j]+=c*row[j-1]; x[i]=-x[i]; }
static inline int delta1(int i){ return -4*x[i]*(g[i]-Aii[i]*x[i]); }

long long greedy1(long long E){
    int improved=1;
    while(improved){ improved=0;
        for(int i=1;i<=N;i++){ int d=delta1(i); if(d<0){ E+=d; flip(i); improved=1; } } }
    return E;
}
long long greedy2(long long E){
    static int d1[N+1];
    for(;;){
        int bd=0,bi=-1,bj=-1;
        for(int i=1;i<=N;i++) d1[i]=delta1(i);
        for(int i=1;i<=N;i++){ int d1i=d1[i],xi=x[i]; int *row=&A[(i-1)*N];
            for(int j=i+1;j<=N;j++){ int d=d1i+d1[j]+8*xi*x[j]*row[j-1]; if(d<bd){bd=d;bi=i;bj=j;} } }
        if(bi<0) return E;
        E+=bd; flip(bi); flip(bj);
    }
}

int main(int argc,char**argv){
    clock_t t0=clock();
    buildA();
    double timelimit = argc>1?atof(argv[1]):30.0;
    if(argc>2) rngs ^= (unsigned long long)atoll(argv[2])*2654435761ULL+12345;
    for(int i=0;i<20;i++) rnd64();
    outf = argc>3?argv[3]:"/work/best.txt";
    int tmin = argc>4?atoi(argv[4]):10;
    int tmax = argc>5?atoi(argv[5]):40;
    int pol  = argc>6?atoi(argv[6]):0;   /* 0: no g2 in loop, 1: g2 on new best */
    loadSeq(outf);
    long long E=energyOf(x);
    bestE=E; memcpy(bestx,x,sizeof(int)*(N+1));
    printf("loaded E=%lld\n",E);
    static long long tabu[N+1];
    memset(tabu,0,sizeof(tabu));
    long long it=0, lastimp=0; long long steps=0;
    long long bestAtStart=bestE;
    while((double)(clock()-t0)/CLOCKS_PER_SEC < timelimit){
        for(int batch=0;batch<1000;batch++){
            it++;
            int bi=-1; int bd=1<<30;
            for(int i=1;i<=N;i++){
                int d=delta1(i);
                if(tabu[i]<=it || E+d<bestE){ if(d<bd){bd=d;bi=i;} }
            }
            if(bi<0){ /* all tabu: clear */
                memset(tabu,0,sizeof(tabu)); bi=1+rndint(N); bd=delta1(bi);
            }
            E+=bd; flip(bi);
            tabu[bi]=it+tmin+rndint(tmax-tmin+1);
            if(E<bestE){
                if(pol==1){ /* polish with g2 */
                    long long E2=greedy2(E);
                    if(E2<bestE){ bestE=E2; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(); }
                    /* continue from current x, E (keep as is) */
                } else {
                    bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest();
                }
                lastimp=it;
            }
        }
        steps=it;
        if((double)(clock()-t0)/CLOCKS_PER_SEC > timelimit) break;
    }
    printf("tabu: bestE=%lld (start %lld) steps=%lld t=%.1f\n",bestE,bestAtStart,steps,(double)(clock()-t0)/CLOCKS_PER_SEC);
    /* final polish from best */
    memcpy(x,bestx,sizeof(int)*(N+1)); E=energyOf(x);
    E=greedy1(E); E=greedy2(E);
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(int)*(N+1)); }
    saveBest();
    printf("final bestE=%lld direct=%lld\n",bestE,energyDirect(bestx));
    return 0;
}

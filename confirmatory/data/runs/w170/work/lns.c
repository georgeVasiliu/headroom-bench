#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int M[N+1][N+1];
static int Mii[N+1];
static signed char x[N+1], bestx[N+1];
static int g[N+1];
static long long E, bestE;
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>11); }
static void build_M(void){
    memset(M,0,sizeof(M));
    for(int d=1;d<=N;d++){ int L=N/d;
        for(int a=1;a<=L;a++)for(int b=a;b<=L;b++){
            int i=a*d,j=b*d; int v=(a==b)?(L-a+1):(L-b+1);
            M[i][j]+=v; if(i!=j) M[j][i]+=v;
        }}
    for(int i=1;i<=N;i++) Mii[i]=M[i][i];
}
static inline void flip(int i){
    int xi=x[i]; E += -4*xi*g[i]+4*Mii[i];
    const int*row=M[i]; int d2=-2*xi;
    for(int j=1;j<=N;j++) g[j]+=d2*row[j];
    x[i]=-xi;
}
static void compute_g(void){
    for(int i=1;i<=N;i++){ int s=0; const int*row=M[i]; for(int j=1;j<=N;j++) s+=row[j]*x[j]; g[i]=s; }
    E=0; for(int i=1;i<=N;i++) E+=(long long)x[i]*g[i];
}
static void save(const char*fn){ FILE*f=fopen(fn,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void load(const char*fn){
    FILE*f=fopen(fn,"r"); int c,k=0;
    while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} }
    fclose(f); if(k!=N){ fprintf(stderr,"load fail %d\n",k); exit(1);} }
static void descend(void){
    int improved=1;
    while(improved){ improved=0;
        for(int i=1;i<=N;i++){ int xi=x[i]; int delta=-4*xi*g[i]+4*Mii[i];
            if(delta<0){ flip(i); improved=1; } }
    }
}
int main(int argc,char**argv){
    double secs=argc>1?atof(argv[1]):10.0;
    unsigned long long seed=argc>2?strtoull(argv[2],0,10):1ULL;
    const char*out=argc>3?argv[3]:"blns.txt";
    const char*in=argc>4?argv[4]:"";
    int s=argc>5?atoi(argv[5]):14;
    int stall_lim=argc>6?atoi(argv[6]):3000;
    rs=seed*2654435761ULL+1; for(int i=0;i<20;i++) rnd();
    build_M();
    if(in[0]) load(in); else for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
    compute_g(); descend();
    bestE=E; memcpy(bestx,x,sizeof(x)); save(out);
    fprintf(stderr,"start E=%lld\n",E);
    int idx[32],gl[32]; signed char xl[32];
    clock_t c0=clock(); long long moves=0, succ=0; int stall=0;
    long long masklim = 1LL<<s;
    while(1){
        if((moves&255)==0){ double el=(double)(clock()-c0)/CLOCKS_PER_SEC; if(el>secs) break; }
        /* pick subset */
        int used[32]; int cnt=0;
        for(int k=0;k<s;k++){
            int p; int tries2=0;
            do{ p=1+(int)(rnd()%(unsigned)N); tries2++; }while(tries2<50 && (x[p]==0));
            int dup=0; for(int q=0;q<cnt;q++) if(used[q]==p) dup=1;
            if(dup){ k--; continue; }
            used[cnt++]=p; idx[k]=p; xl[k]=x[p]; gl[k]=g[p];
        }
        long long Ecur=E, bestLocal=E; long long bestMask=0;
        for(long long t=1;t<masklim;t++){
            int b=__builtin_ctzll((unsigned long long)t);
            int xi=xl[b]; int pi=idx[b];
            Ecur += -4*xi*gl[b] + 4*Mii[pi];
            const int*row=M[pi]; int d2=-2*xi;
            for(int k=0;k<s;k++) gl[k]+=d2*row[idx[k]];
            xl[b]=-xi;
            if(Ecur<bestLocal){ bestLocal=Ecur; bestMask=t; }
        }
        moves++;
        if(bestMask){
            long long gray = bestMask ^ (bestMask>>1);
            for(int k=0;k<s;k++) if((gray>>k)&1) flip(idx[k]);
            succ++; stall=0;
            if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out);
                fprintf(stderr,"E=%lld t=%.1f moves=%lld\n",bestE,(double)(clock()-c0)/CLOCKS_PER_SEC,moves); }
        } else {
            stall++;
            if(stall>stall_lim){
                stall=0;
                memcpy(g, g, sizeof(g));
                /* perturb: random kick then descend; accept if better than E */
                signed char xs[N+1]; int gs[N+1]; long long Eold=E;
                memcpy(xs,x,sizeof(x)); memcpy(gs,g,sizeof(g));
                int k=2+(int)(rnd()%6u);
                for(int t=0;t<k;t++) flip(1+(int)(rnd()%(unsigned)N));
                descend();
                if(E>Eold){ memcpy(x,xs,sizeof(x)); memcpy(g,gs,sizeof(g)); E=Eold; }
                else if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save(out); }
            }
        }
    }
    fprintf(stderr,"final best=%lld moves=%lld succ=%lld\n",bestE,moves,succ);
    return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define PAD 200
#define OFF 400

static int a[PAD+2];
static int bb[4*PAD+8];
static long long C[PAD+2];
static int tabu[PAD+2];
static int bestA[PAD+2];
static long long bestE = 1000000000000LL;
static unsigned long long rs;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void syncbb(void){ memset(bb,0,sizeof(bb)); for(int i=1;i<=N;i++) bb[OFF+i]=a[i]; }

static long long computeE(void){
    long long E=0;
    for(int k=1;k<N;k++){
        long long c=0;
        for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k];
        C[k]=c; E+=c*c;
    }
    return E;
}

static void save(const char*path,long long E){
    FILE*f=fopen(path,"w");
    for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    printf("E=%lld score=%lld\n",E,(long long)(15842000000LL/E)); fflush(stdout);
}

static double cpu(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
    long long seed = argc>1?atoll(argv[1]):12345;
    double tlimit = argc>2?atof(argv[2]):10.0;
    int tenure = argc>3?atoi(argv[3]):70;
    const char*out = argc>4?argv[4]:"/work/labs/best.txt";
    const char*in  = argc>5?argv[5]:NULL;
    long long stag = argc>6?atoll(argv[6]):20000;
    int kickmax = argc>7?atoi(argv[7]):8;
    int tjit = argc>8?atoi(argv[8]):0;
    rs = (unsigned long long)seed*2654435761ULL + 88172645463325252ULL;
    if(!rs) rs=12345;
    for(int i=0;i<20;i++) xr();
    int haveBest=0;
    if(in){
        FILE*f=fopen(in,"r"); if(f){
            int c,cnt=0;
            while((c=fgetc(f))!=EOF && cnt<N){ if(c=='+'||c=='-'){ a[++cnt]= c=='+'?1:-1; } }
            fclose(f);
            if(cnt==N){
                long long E=computeE(); syncbb();
                if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*(N+2)); haveBest=1; }
                printf("init E=%lld\n",E);
            }
        }
    }
    double t0=cpu();
    long long iters=0, chains=0;
    while(cpu()-t0 < tlimit){
        if(haveBest){
            memcpy(a,bestA,sizeof(int)*(N+2));
            int k = 1 + rnd(kickmax);
            for(int t=0;t<k;t++){ int j=1+rnd(N); a[j]=-a[j]; }
        } else {
            for(int i=1;i<=N;i++) a[i]= (xr()&1)?1:-1;
        }
        long long E=computeE();
        syncbb();
        for(int j=1;j<=N;j++) tabu[j]=-1000000;
        long long localbest=E;
        long long lastimp=0;
        chains++;
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*(N+2)); haveBest=1; save(out,bestE); }
        for(long long iter=1;;iter++){
            iters++;
            if((iters&511)==0 && cpu()-t0>=tlimit) goto done;
            long long bd=LLONG_MAX; int bj=-1; int cnt=0;
            for(int j=1;j<=N;j++){
                if(iter-tabu[j] < tenure+ (tjit?rnd(tjit):0)) continue;
                const int*pj = bb+OFF+j;
                long long A=0,B=0;
                for(int k=1;k<N;k++){
                    int p = pj[k]+pj[-k];
                    A += C[k]*(long long)p;
                    B += (long long)p*p;
                }
                long long d = -4LL*a[j]*A + 4*B;
                if(d<bd){ bd=d; bj=j; cnt=1; }
                else if(d==bd){ cnt++; if(rnd(cnt)==0) bj=j; }
            }
            if(bj<0) continue;
            int m=bj; int am=a[m];
            for(int k=1;k<N;k++){
                int p = bb[OFF+m+k]+bb[OFF+m-k];
                C[k] += -2LL*am*p;
            }
            a[m]=-am; bb[OFF+m]=-am;
            E += bd;
            tabu[m]=(int)iter;
            if(E<localbest){
                localbest=E; lastimp=iter;
                if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(int)*(N+2)); haveBest=1; save(out,bestE); }
            }
            if(iter-lastimp>stag) break;
        }
    }
done:
    printf("done iters=%lld chains=%lld bestE=%lld\n",iters,chains,bestE);
    return 0;
}

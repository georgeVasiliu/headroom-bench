/* search inside the 89-dim family: a_i=x_i (i<=89), a_{179-i}=(-1)^{i+1}x_i, a_90=a_89
   -> all even-shift aperiodic correlations are exactly 0 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define OFF 400
static int a[N+2];
static int bb[4*200+8];
static long long C[N+2];      /* full set of correlations (even ones stay 0) */
static int bestA[N+2];
static long long bestE=1000000000000LL;
static unsigned long long rs;
static int tabu[N+2];
static double T0;
static long long iters=0;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }
static double cpu(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void syncbb(void){ memset(bb,0,sizeof(bb)); for(int i=1;i<=N;i++) bb[OFF+i]=a[i]; }

static long long computeE(void){ /* full E, also fills C[] */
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

/* ---- family parametrisation ---- */
static void build_from_x(int*x){
    for(int i=1;i<=89;i++){
        a[i]=x[i];
        a[179-i]= ((i+1)&1)? -x[i] : x[i];   /* (-1)^{i+1} x_i */
    }
    a[90]=x[89];
}

/* delta over odd k only for flipping position i */
static inline long long dodd(int i){
    const int*pj=bb+OFF+i;
    long long A=0,B=0;
    for(int k=1;k<N;k+=2){
        int p=pj[k]+pj[-k];
        A += C[k]*(long long)p;
        B += (long long)p*p;
    }
    return -4LL*a[i]*A+4*B;
}
static inline void flipodd(int m){
    int am=a[m];
    for(int k=1;k<N;k+=2){
        int p=bb[OFF+m+k]+bb[OFF+m-k];
        C[k] += -2LL*am*p;
    }
    a[m]=-am; bb[OFF+m]=-am;
}
static inline long long dodd2(int i,int j){
    long long d1=dodd(i);
    flipodd(i);
    long long d2=dodd(j);
    flipodd(i); /* undo */
    return d1+d2;
}

/* full 178-dim tabu polish */
static long long dfull(int j){
    const int*pj=bb+OFF+j;
    long long A=0,B=0;
    for(int k=1;k<N;k++){
        int p=pj[k]+pj[-k];
        A+=C[k]*(long long)p; B+=(long long)p*p;
    }
    return -4LL*a[j]*A+4*B;
}
static void flipfull(int m){
    int am=a[m];
    for(int k=1;k<N;k++){ int p=bb[OFF+m+k]+bb[OFF+m-k]; C[k]+= -2LL*am*p; }
    a[m]=-am; bb[OFF+m]=-am;
}

int main(int argc,char**argv){
    long long seed=argc>1?atoll(argv[1]):1;
    double tlimit=argc>2?atof(argv[2]):10.0;
    int tenure=argc>3?atoi(argv[3]):20;
    const char*out=argc>4?argv[4]:"/work/labs/best4.txt";
    double famfrac=argc>5?atof(argv[5]):0.7;
    rs=(unsigned long long)seed*2654435761ULL+88172645463325252ULL; if(!rs) rs=7;
    for(int i=0;i<20;i++) xr();
    T0=cpu();
    int x[90];
    double t1=tlimit*famfrac;
    /* ---- phase 1: tabu over 89 free bits ---- */
    long long chains=0;
    while(cpu()-T0<t1){
        for(int i=1;i<=89;i++) x[i]=(xr()&1)?1:-1;
        build_from_x(x); syncbb();
        long long E=computeE();
        /* sanity: even correlations must vanish */
        long long ev=0; for(int k=2;k<N;k+=2) ev+=C[k]*C[k];
        if(ev!=0){ printf("BAD even %lld\n",ev); return 1; }
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);}
        for(int j=1;j<=89;j++) tabu[j]=-1000000;
        long long lb=E; long long lastimp=0; chains++;
        for(long long it=1;;it++){
            iters++;
            if((iters&1023)==0 && cpu()-T0>=t1) goto phase2;
            long long bd=LLONG_MAX; int bj=-1,cnt=0;
            for(int t=1;t<=89;t++){
                if(it-tabu[t]<tenure) continue;
                long long d=dodd2(t,179-t);
                if(d<bd){bd=d;bj=t;cnt=1;}
                else if(d==bd){cnt++; if(rnd(cnt)==0) bj=t;}
            }
            if(bj<0) continue;
            /* apply double flip */
            int i=bj,j=179-bj;
            long long d1=dodd(i); flipodd(i); flipodd(j);
            x[bj]=-x[bj];
            E += bd;
            tabu[bj]=(int)it;
            if(E<lb){ lb=E; lastimp=it;
                if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);} }
            if(it-lastimp>300000) break;
        }
    }
phase2:
    printf("phase1 done iters=%lld bestE=%lld\n",iters,bestE); fflush(stdout);
    /* ---- phase 2: full 178-dim tabu polish from best ---- */
    {
      double t2=tlimit;
      int have=1;
      while(cpu()-T0<t2){
        if(have){ memcpy(a,bestA,sizeof(int)*(N+2)); int k=1+rnd(3); for(int t=0;t<k;t++){int j=1+rnd(N); a[j]=-a[j];} }
        else { for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1; }
        syncbb(); long long E=computeE();
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);}
        for(int j=1;j<=N;j++) tabu[j]=-1000000;
        long long lb=E,lastimp=0;
        for(long long it=1;;it++){
            iters++;
            if((iters&1023)==0 && cpu()-T0>=t2) goto done;
            long long bd=LLONG_MAX;int bj=-1,cnt=0;
            for(int j=1;j<=N;j++){
                if(it-tabu[j]<tenure) continue;
                long long d=dfull(j);
                if(d<bd){bd=d;bj=j;cnt=1;} else if(d==bd){cnt++; if(rnd(cnt)==0) bj=j;}
            }
            if(bj<0) continue;
            flipfull(bj); E+=bd; tabu[bj]=(int)it;
            if(E<lb){lb=E;lastimp=it;
                if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+2));save(out,bestE);} }
            if(it-lastimp>100000) break;
        }
      }
    }
done:
    printf("done iters=%lld bestE=%lld\n",iters,bestE);
    return 0;
}

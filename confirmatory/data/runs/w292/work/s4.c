#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int N=178,M=89;
static int8_t a[256];
static int C[256];
static long long E;
static int skew;
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void recompute(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline void doflip(int i){int ai=a[i];for(int k=1;k<N;k++){int s=0;if(i+k<N)s+=a[i+k];if(i-k>=0)s+=a[i-k];int nc=C[k]-2*ai*s;E+=(long long)nc*nc-(long long)C[k]*C[k];C[k]=nc;}a[i]=-ai;}
static inline int partner(int i){return N-1-i;}
static inline long long evalpair(int i,int p){
    long long dE=0;
    if(p<0){
        for(int k=1;k<N;k++){int d=0;if(i+k<N)d+=a[i]*a[i+k];if(i-k>=0)d+=a[i-k]*a[i];d=-2*d;int nc=C[k]+d;dE+=(long long)nc*nc-(long long)C[k]*C[k];}
        return dE;
    }
    for(int k=1;k<N;k++){int d=0;
        if(i+k<N&&i+k!=p)d+=a[i]*a[i+k];
        if(i-k>=0&&i-k!=p)d+=a[i-k]*a[i];
        if(p+k<N)d+=a[p]*a[p+k];
        if(p-k>=0)d+=a[p-k]*a[p];
        d=-2*d;int nc=C[k]+d;dE+=(long long)nc*nc-(long long)C[k]*C[k];}
    return dE;
}
static void applyflip(int i,int p){doflip(i);if(p>=0)doflip(p);}
static long long bestE;static int8_t besta[256];static const char*outfile;
static void savebest(void){FILE*f=fopen(outfile,"w");if(!f)return;for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static uint64_t rs;static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}

int main(int argc,char**argv){
    double tlimit=atof(argv[1]);
    rs=(uint64_t)atoll(argv[2]);
    skew=atoi(argv[3]);
    outfile=argv[4];
    int tmin=atoi(argv[5]),tspan=atoi(argv[6]);
    int nfree=skew?M:N;
    double t0=now();
    bestE=1LL<<60;
    static int tabu[256];
    /* optional seed file */
    if(argc>7){
        FILE*f=fopen(argv[7],"r");
        if(f){char buf[4096];int n=0;while(fgets(buf,sizeof buf,f)){for(char*q=buf;*q;q++){if(*q=='+'||*q=='-'){a[n++]=(*q=='+')?1:-1;if(n>=N)break;}}if(n>=N)break;}
            fclose(f);
            if(n>=N){recompute();bestE=E;memcpy(besta,a,N);savebest();
                fprintf(stderr,"seed E=%lld\n",E);}
        }
    }
    int restart=0;
    while(now()-t0<tlimit){
        if(restart>0&&bestE<(1LL<<60)){
            memcpy(a,besta,N);
            int kbits=2+rnd()%12;
            for(int t=0;t<kbits;t++){int i=rnd()%nfree;a[i]=-a[i];if(skew)a[partner(i)]=-a[partner(i)];}
        } else {
            for(int i=0;i<M;i++)a[i]=(rnd()&1)?1:-1;
            if(skew)for(int i=0;i<M;i++){int p=partner(i);int e=(p-M+1)&1;a[p]=(int8_t)((e?-1:1)*a[i]);}
            else for(int i=M;i<N;i++)a[i]=(rnd()&1)?1:-1;
        }
        recompute();
        memset(tabu,0,sizeof(tabu));
        long long localbest=E;static int8_t locala[256];memcpy(locala,a,N);
        long long lastimp=0;
        long long staglim=(long long)300*nfree;
        for(long long iter=1;;iter++){
            if((iter&127)==0&&now()-t0>=tlimit)break;
            long long bd=1LL<<62;int bi=-1;
            for(int i=0;i<nfree;i++){
                int p=skew?partner(i):-1;
                long long d=evalpair(i,p);
                if(tabu[i]>iter&&!(E+d<localbest))continue;
                if(d<bd||(d==bd&&(rnd()&1))){bd=d;bi=i;}
            }
            if(bi<0)bi=rnd()%nfree;
            int p=skew?partner(bi):-1;
            applyflip(bi,p);
            tabu[bi]=(int)(iter+tmin+(int)(rnd()%tspan));
            if(E<localbest){localbest=E;memcpy(locala,a,N);lastimp=iter;
                if(E<bestE){bestE=E;memcpy(besta,a,N);savebest();
                    fprintf(stderr,"[%.1fs] E=%lld F=%.4f score=%lld\n",now()-t0,E,(double)N*N/(2.0*E),15842000000LL/E);}
            }
            if(iter-lastimp>staglim){memcpy(a,locala,N);recompute();break;}
        }
        restart++;
    }
    fprintf(stderr,"DONE bestE=%lld F=%.5f score=%lld restarts=%d\n",bestE,(double)N*N/(2.0*bestE),15842000000LL/bestE,restart);
    return 0;
}

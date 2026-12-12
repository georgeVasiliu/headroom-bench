#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 178
#define N3 (3*N-2)
#define OFF (N-1)
static int pad[N3], Rv[N3], Cv[N], av[N], dEv[N];
static long long E;
static int gbest[N]; static long long gbestE=(1LL<<62);
static const char *outpath="/work/best.txt";
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(uint64_t)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }
static double now_s(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void rebuild(void){
    memset(pad,0,sizeof(pad));
    for(int i=0;i<N;i++) pad[OFF+i]=av[i];
    for(int i=0;i<N3;i++) Rv[i]=pad[N3-1-i];
    for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=av[i]*av[i+k]; Cv[k]=s; }
    E=0; for(int k=1;k<N;k++) E+=(long long)Cv[k]*Cv[k];
}
static inline long long delta_at(int j){
    const int * restrict p=pad+OFF+j; const int * restrict q=Rv+(2*(N-1)-j); const int * restrict c=Cv;
    int P=0,Q=0;
    for(int k=1;k<N;k++){ int s=p[k]+q[k]; P+=c[k]*s; Q+=s*s; }
    return 4*(Q-av[j]*P);
}
static inline void scan(void){ for(int j=0;j<N;j++) dEv[j]=(int)delta_at(j); }
static inline void apply2(int j,long long d){
    int aj=av[j];
    for(int k=1;k<N;k++){ int s=pad[OFF+j+k]+pad[OFF+j-k]; Cv[k]+=-2*aj*s; }
    av[j]=-aj; pad[OFF+j]=-aj; Rv[2*(N-1)-j]=-aj; E+=d;
}
static void record(void){
    if(E<gbestE){ gbestE=E; memcpy(gbest,av,sizeof(av));
        FILE *f=fopen(outpath,"w"); if(f){ for(int i=0;i<N;i++) fputc(av[i]>0?'+':'-',f); fputc('\n',f); fclose(f);} }
}
static void random_seq(void){ for(int i=0;i<N;i++) av[i]=(rnd64()&1)?1:-1; rebuild(); }
static void legendre_seq(int p,int r){
    int isq[1024]; memset(isq,0,sizeof(isq));
    for(int x=1;x<p;x++) isq[(long long)x*x%p]=1;
    for(int i=0;i<N;i++){ int t=(i+r)%p; av[i]=(t==0)?1:(isq[t]?1:-1); }
    rebuild();
}
static void descend(void){
    for(;;){ scan(); int bj=-1; long long bd=0;
        for(int j=0;j<N;j++) if(dEv[j]<bd){ bd=dEv[j]; bj=j; }
        if(bj<0) break; apply2(bj,bd); if(E<gbestE) record(); }
}
static void sa_run(double tend,double T0,double T1,long long cyc){
    long long it=0;
    while(now_s()<tend){
        double frac=(double)(it%cyc)/cyc;
        double T=T0*pow(T1/T0,frac);
        for(long long c=0;c<cyc;c++){
            int j=rndi(N); long long d=delta_at(j);
            if(d<=0 || rndd()<exp(-(double)d/T)){ apply2(j,d); if(E<gbestE) record(); }
            if((c&65535)==0 && now_s()>=tend) break;
        }
        it+=cyc;
        /* restart from best if much worse */
        if(E>gbestE+ (long long)(0.15*gbestE)+200){ memcpy(av,gbest,sizeof(av)); rebuild(); }
    }
}
static void lahc_run(double tend,long long L){
    long long *h=malloc(sizeof(long long)*L);
    for(long long i=0;i<L;i++) h[i]=E;
    long long it=0;
    while(now_s()<tend){
        int j=rndi(N); long long d=delta_at(j);
        long long nE=E+d;
        long long v=h[it%L];
        if(nE<=E || nE<=v){ apply2(j,d); if(E<gbestE) record(); }
        if(E<h[it%L]) h[it%L]=E;
        it++;
        if((it&65535)==0 && now_s()>=tend) break;
    }
    free(h);
}
static void tabu_sub(double tend,int tenure_base,long long staglim,int S){
    int tabu[N]; memset(tabu,0,sizeof(tabu));
    long long locbest=E; int locA[N]; memcpy(locA,av,sizeof(av));
    long long it=0,lastimp=0;
    while(now_s()<tend){
        it++;
        int bj=-1; long long bd=0;
        for(int t=0;t<S;t++){
            int j=rndi(N);
            long long d=delta_at(j);
            if(tabu[j]>it && E+d>=locbest) continue;
            if(bj<0||d<bd){ bd=d; bj=j; }
        }
        if(bj<0) continue;
        apply2(bj,bd); tabu[bj]=it+tenure_base+rndi(tenure_base);
        if(E<locbest){ locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; if(E<gbestE) record(); }
        if(it-lastimp>staglim){ memcpy(av,locA,sizeof(av)); rebuild();
            int q=4+rndi(10); for(int t=0;t<q;t++){ int j=rndi(N); apply2(j,delta_at(j)); }
            descend(); locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; }
    }
}

static void descend2(void){
    for(;;){
        int bi=-1,bj=-1; long long bd=0;
        for(int i=0;i<N;i++){
            long long d1=delta_at(i); apply2(i,d1);
            for(int j=i+1;j<N;j++){
                long long d2=delta_at(j);
                if(d1+d2<bd){ bd=d1+d2; bi=i; bj=j; }
            }
            apply2(i,d1);
        }
        if(bi<0) break;
        long long d1=delta_at(bi); apply2(bi,d1);
        long long d2=delta_at(bj); apply2(bj,d2);
        if(E<gbestE) record();
    }
}
static void tabu_elite(double tend,int tenure,long long staglim){
    int tabu[N]; memset(tabu,0,sizeof(tabu));
    long long locbest=E; int locA[N]; memcpy(locA,av,sizeof(av));
    long long it=0,lastimp=0;
    while(now_s()<tend){
        it++; scan(); int bj=-1; long long bd=0;
        for(int j=0;j<N;j++){ long long d=dEv[j];
            if(tabu[j]>it && E+d>=locbest) continue;
            if(bj<0||d<bd){ bd=d; bj=j; } }
        if(bj<0){ bj=0; bd=dEv[0]; for(int j=1;j<N;j++) if(dEv[j]<bd){bd=dEv[j];bj=j;} }
        apply2(bj,bd); tabu[bj]=it+tenure+rndi(tenure);
        if(E<locbest){ locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; if(E<gbestE) record(); }
        if(it-lastimp>staglim){
            int c=rndi(100);
            if(c<30 || gbestE>=(1LL<<60)){ random_seq(); }
            else if(c<70){ memcpy(av,gbest,sizeof(av)); rebuild(); int q=12+rndi(30);
                for(int t=0;t<q;t++){ int j=rndi(N); apply2(j,delta_at(j)); } }
            else { memcpy(av,locA,sizeof(av)); rebuild(); int q=3+rndi(10);
                for(int t=0;t<q;t++){ int j=rndi(N); apply2(j,delta_at(j)); } }
            descend(); memset(tabu,0,sizeof(tabu));
            locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it;
        }
    }
}

int main(int argc,char**argv){
    int mode=argc>1?atoi(argv[1]):0;
    double tlimit=argc>2?atof(argv[2]):10.0;
    if(argc>3) rs=strtoull(argv[3],0,10)|1ULL;
    if(argc>4) outpath=argv[4];
    double a5=argc>5?atof(argv[5]):0, a6=argc>6?atof(argv[6]):0, a7=argc>7?atof(argv[7]):0;
    double t0=now_s();
    if(mode==0){ /* full-scan tabu */
        int tenure=(int)(a5?a5:10); long long stag=(long long)(a6?a6:14680);
        while(now_s()-t0<tlimit){ random_seq(); descend();
            int tabu[N]; memset(tabu,0,sizeof(tabu));
            long long locbest=E; int locA[N]; memcpy(locA,av,sizeof(av));
            long long it=0,lastimp=0;
            while(now_s()-t0<tlimit){
                it++; scan(); int bj=-1; long long bd=0;
                for(int j=0;j<N;j++){ long long d=dEv[j];
                    if(tabu[j]>it && E+d>=locbest) continue;
                    if(bj<0||d<bd){ bd=d; bj=j; } }
                if(bj<0){ bj=0; bd=dEv[0]; for(int j=1;j<N;j++) if(dEv[j]<bd){bd=dEv[j];bj=j;} }
                apply2(bj,bd); tabu[bj]=it+tenure+rndi(tenure);
                if(E<locbest){ locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; if(E<gbestE) record(); }
                if(it-lastimp>stag){ memcpy(av,locA,sizeof(av)); rebuild();
                    int q=4+rndi(10); for(int t=0;t<q;t++){ int j=rndi(N); apply2(j,delta_at(j)); }
                    descend(); locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; }
            }
        }
    } else if(mode==1){
        int tenure=(int)(a5?a5:10);
        long long se[1024]; int sr[1024]; int p=179;
        for(int r=0;r<p;r++){ legendre_seq(p,r); descend(); se[r]=E; sr[r]=r; }
        for(int i=0;i<p;i++) for(int j=i+1;j<p;j++) if(se[j]<se[i]){ long long t=se[i];se[i]=se[j];se[j]=t; int u=sr[i];sr[i]=sr[j];sr[j]=u; }
        legendre_seq(p,sr[0]); descend();
        tabu_elite(t0+tlimit,tenure,8000);
    } else if(mode==3){ /* SA cycling from random */
        double T0=a5?a5:30, T1=a6?a6:0.1; long long cyc=(long long)(a7?a7:2000000);
        while(now_s()-t0<tlimit){ random_seq(); descend(); sa_run(t0+tlimit,T0,T1,cyc); }
    } else if(mode==4){ /* LAHC from random */
        long long L=(long long)(a5?a5:20000);
        while(now_s()-t0<tlimit){ random_seq(); descend(); lahc_run(t0+tlimit,L); }
    } else if(mode==5){ /* subset tabu */
        int tenure=(int)(a5?a5:10); int S=(int)(a6?a6:24); long long stag=(long long)(a7?a7:60000);
        while(now_s()-t0<tlimit){ random_seq(); descend(); tabu_sub(t0+tlimit,tenure,stag,S); }
    } else if(mode==6){
        int tenure=(int)(a5?a5:10); long long stag=(long long)(a6?a6:8000);
        while(now_s()-t0<tlimit){ random_seq(); descend(); tabu_elite(t0+tlimit,tenure,stag); }
    } else if(mode==8){
        FILE *f=fopen(argv[7],"r"); if(!f) return 1; int k=0; int ch;
        while((ch=fgetc(f))!=EOF && k<N){ if(ch=='+') av[k++]=1; else if(ch=='-') av[k++]=-1; }
        fclose(f); rebuild(); record();
        int tenure=(int)(a6?a6:10);
        tabu_elite(t0+tlimit,tenure,8000);
    }
    if(gbestE<(1LL<<60)){
        memcpy(av,gbest,sizeof(av)); rebuild(); descend(); descend2();
        printf("polished E=%lld\n",gbestE);
    }
    printf("mode %d bestE %lld F %.4f score %lld\n",mode,gbestE,(double)N*N/(2.0*(double)gbestE),(long long)(1000000.0*(double)N*N/(2.0*(double)gbestE)));
    fflush(stdout); return 0;
}

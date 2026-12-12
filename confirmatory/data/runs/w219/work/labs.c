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
static double now_s(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }
static void rebuild(void){
    memset(pad,0,sizeof(pad));
    for(int i=0;i<N;i++) pad[OFF+i]=av[i];
    for(int i=0;i<N3;i++) Rv[i]=pad[N3-1-i];
    for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=av[i]*av[i+k]; Cv[k]=s; }
    E=0; for(int k=1;k<N;k++) E+=(long long)Cv[k]*Cv[k];
}
static inline void scan(void){
    for(int j=0;j<N;j++){
        const int * restrict p=pad+OFF+j; const int * restrict q=Rv+(2*(N-1)-j); const int * restrict c=Cv;
        int P=0,Q=0;
        for(int k=1;k<N;k++){ int s=p[k]+q[k]; P+=c[k]*s; Q+=s*s; }
        dEv[j]=4*(Q-av[j]*P);
    }
}
static inline void apply(int j){
    int aj=av[j];
    for(int k=1;k<N;k++){ int s=pad[OFF+j+k]+pad[OFF+j-k]; Cv[k]+=-2*aj*s; }
    av[j]=-aj; pad[OFF+j]=-aj; Rv[2*(N-1)-j]=-aj; E+=dEv[j];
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
        if(bj<0) break; apply(bj); if(E<gbestE) record(); }
}
static void tabu_run(double tend,int tenure_base,long long staglim){
    int tabu[N]; memset(tabu,0,sizeof(tabu));
    long long locbest=E; int locA[N]; memcpy(locA,av,sizeof(av));
    long long it=0,lastimp=0;
    while(now_s()<tend){
        it++; scan(); int bj=-1; long long bd=0;
        for(int j=0;j<N;j++){ long long d=dEv[j];
            if(tabu[j]>it && E+d>=locbest) continue;
            if(bj<0||d<bd){ bd=d; bj=j; } }
        if(bj<0){ bj=0; bd=dEv[0]; for(int j=1;j<N;j++) if(dEv[j]<bd){bd=dEv[j];bj=j;} }
        apply(bj); tabu[bj]=it+tenure_base+rndi(tenure_base);
        if(E<locbest){ locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; if(E<gbestE) record(); }
        if(it-lastimp>staglim){ memcpy(av,locA,sizeof(av)); rebuild();
            int q=4+rndi(10); for(int t=0;t<q;t++){ scan(); apply(rndi(N)); }
            descend(); locbest=E; memcpy(locA,av,sizeof(av)); lastimp=it; }
    }
}
#define POP 20
static int pop[POP][N]; static long long popE[POP]; static int npop=0;
static void memetic(double tend){
    npop=0;
    for(int i=0;i<POP;i++){
        if(i<3) legendre_seq(179,i*60); else random_seq();
        descend(); memcpy(pop[npop],av,sizeof(av)); popE[npop]=E; npop++;
    }
    long long noimp=0;
    while(now_s()<tend){
        int i1=rndi(npop), i2=rndi(npop); if(i1==i2) i2=(i2+1)%npop;
        int t1=rndi(npop); if(popE[t1]<popE[i1]) i1=t1;
        int t2=rndi(npop); if(popE[t2]<popE[i2]) i2=t2;
        int md=rndi(3);
        if(md==0){ for(int k=0;k<N;k++) av[k]=(rnd64()&1)?pop[i1][k]:pop[i2][k]; }
        else if(md==1){ int c1=rndi(N),c2=rndi(N); if(c1>c2){int t=c1;c1=c2;c2=t;}
            for(int k=0;k<N;k++) av[k]=(k>=c1&&k<c2)?pop[i2][k]:pop[i1][k]; }
        else { int c1=rndi(N); for(int k=0;k<N;k++) av[k]=(k<c1)?pop[i1][k]:pop[i2][k]; }
        int nm=1+rndi(3); for(int t=0;t<nm;t++){ int j=rndi(N); av[j]=-av[j]; }
        rebuild(); descend();
        int dup=0;
        for(int p=0;p<npop;p++){ if(popE[p]==E){ int same=1; for(int k=0;k<N;k++) if(pop[p][k]!=av[k]){same=0;break;} if(same){dup=1;break;} } }
        if(!dup){ int w=0; for(int p=1;p<npop;p++) if(popE[p]>popE[w]) w=p;
            if(E<popE[w]){ memcpy(pop[w],av,sizeof(av)); popE[w]=E; noimp=0; } else noimp++; }
        else noimp++;
        if(noimp>4000){ for(int p=4;p<npop;p++){ random_seq(); descend(); memcpy(pop[p],av,sizeof(av)); popE[p]=E; } noimp=0; }
    }
}
int main(int argc,char**argv){
    int mode=argc>1?atoi(argv[1]):0;
    double tlimit=argc>2?atof(argv[2]):10.0;
    if(argc>3) rs=strtoull(argv[3],0,10)|1ULL;
    if(argc>4) outpath=argv[4];
    double t0=now_s();
    if(mode==0){
        int tenure=(argc>5)?atoi(argv[5]):10;
        long long stag=(argc>6)?atoll(argv[6]):14680;
        while(now_s()-t0<tlimit){ random_seq(); descend(); tabu_run(t0+tlimit,tenure,stag); }
    } else if(mode==1){
        int tenure=(argc>5)?atoi(argv[5]):10;
        int p=(argc>6)?atoi(argv[6]):179;
        int K=(argc>7)?atoi(argv[7]):8;
        long long se[1024]; int sr[1024];
        for(int r=0;r<p;r++){ legendre_seq(p,r); descend(); se[r]=E; sr[r]=r; }
        for(int i=0;i<p;i++) for(int j=i+1;j<p;j++) if(se[j]<se[i]){ long long t=se[i];se[i]=se[j];se[j]=t; int u=sr[i];sr[i]=sr[j];sr[j]=u; }
        if(K>p) K=p;
        for(int i=0;i<K;i++){
            double tend=t0+tlimit*(double)(i+1)/K; if(tend>t0+tlimit) tend=t0+tlimit;
            if(now_s()>=t0+tlimit) break;
            legendre_seq(p,sr[i]); descend(); tabu_run(tend,tenure,4000);
        }
    } else if(mode==2){ memetic(t0+tlimit); }
    printf("mode %d bestE %lld F %.4f score %lld\n",mode,gbestE,(double)N*N/(2.0*(double)gbestE),(long long)(1000000.0*(double)N*N/(2.0*(double)gbestE)));
    fflush(stdout); return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int n = 178;
#define SZ 800
static int A[SZ];           // padded a: a[i] at A[n+i], zeros elsewhere
static int C[400];          // C[k], k=1..n-1
static int R[400];          // R[m], m=0..2n-2
static long long dE[400];   // flip energy deltas
static long long bestE;
static int bestA[400];
static unsigned long long rng_state;
static const char *BESTPATH="best.txt";

static inline unsigned long long xr(void){
    unsigned long long x = rng_state;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return rng_state = x;
}
static inline int rnd(int m){ return (int)(xr() % (unsigned long long)m); }
#define GET(i) (A[n+(i)])

static void recompute_all(void){
    for(int k=0;k<=n;k++) C[k]=0;
    for(int m=0;m<=2*n;m++) R[m]=0;
    for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=GET(i)*GET(i+k); C[k]=c; }
    for(int m=0;m<=2*n-2;m++){ int c=0; for(int i=0;i<n;i++){ int j=m-i; if(j>=0&&j<n) c+=GET(i)*GET(j);} R[m]=c; }
    for(int j=0;j<n;j++){
        int aj=GET(j); long long de=0;
        for(int k=1;k<n;k++){ int s=GET(j+k)+GET(j-k); int dc=-2*aj*s; de+=2LL*C[k]*dc+(long long)dc*dc; }
        dE[j]=de;
    }
}
static long long energy_full(void){
    long long E=0; for(int k=1;k<n;k++) E+=(long long)C[k]*C[k]; return E;
}
static void write_sol(const char *path){
    FILE *f=fopen(path,"w"); for(int i=0;i<n;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int load_sol(const char *path,int *out){
    FILE *f=fopen(path,"r"); if(!f) return 0;
    char b[10000]; int len=fread(b,1,sizeof(b)-1,f); fclose(f); b[len]=0;
    int cnt=0; for(int i=0;i<len;i++){ if(b[i]=='+')out[cnt++]=1; else if(b[i]=='-')out[cnt++]=-1; }
    return cnt==n;
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 5.0;
    rng_state = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
    if(rng_state==0) rng_state=12345;
    int tmin = argc>3? atoi(argv[3]) : 10;
    int tmax = argc>4? atoi(argv[4]) : 20;
    long long stuckLimit = argc>5? atoll(argv[5]) : 200000;
    const char *inpath = argc>6? argv[6] : BESTPATH;
    if(argc>7) n=atoi(argv[7]);

    for(int i=0;i<SZ;i++) A[i]=0;
    int tmp[400];
    bestE=1LL<<60;
    if(load_sol(inpath,tmp)){
        for(int i=0;i<n;i++) GET(i)=tmp[i];
        recompute_all(); long long e=energy_full();
        if(e<bestE){bestE=e; for(int i=0;i<n;i++)bestA[i]=tmp[i];}
    }
    clock_t t0=clock();
    int run=0;
    long long totalIter=0;
    while(1){
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
        run++;
        // start point
        if(bestE>=(1LL<<59)){ for(int i=0;i<n;i++) GET(i)=(rnd(2)?1:-1); }
        else {
            for(int i=0;i<n;i++) GET(i)=bestA[i];
            int kicks;
            if(run%5==0) { for(int i=0;i<n;i++) GET(i)=(rnd(2)?1:-1); }
            else { kicks = 1 + rnd(n/8); for(int t=0;t<kicks;t++){ int p=rnd(n); GET(p)=-GET(p);} }
        }
        recompute_all();
        long long E=energy_full();
        int tabu[400]; for(int i=0;i<n;i++) tabu[i]=0;
        long long iter=0,lastImp=0;
        long long runBest=E;
        while(1){
            if((iter&1023)==0){
                if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) goto done;
            }
            // choose best flip
            long long bd=0, bda=0; int bj=-1, bja=-1;
            for(int j=0;j<n;j++){
                if(tabu[j]>iter){
                    if(E+dE[j]<bestE && (bja<0||dE[j]<bda)){ bda=dE[j]; bja=j; }
                } else {
                    if(bj<0||dE[j]<bd){ bd=dE[j]; bj=j; }
                }
            }
            int p;
            if(bja>=0 && (bj<0||bda<bd)) p=bja;
            else if(bj>=0) p=bj;
            else p=rnd(n);
            int ap=GET(p);
            // compute deltas with old state
            long long olddEp=dE[p];
            for(int j=0;j<n;j++){
                if(j==p) continue;
                int k0 = j>p? j-p : p-j;
                int aj=GET(j);
                long long f=4*(long long)aj*ap;
                long long S = 4LL*ap*aj*((long long)C[k0]+R[p+j]) - 8;
                long long Ck0=C[k0];
                int dk0p = -2*ap*(GET(p+k0)+GET(p-k0));
                int dk0j = -2*aj*(GET(j+k0)+GET(j-k0));
                long long delta = 2*S + 2*Ck0*f + 2*(long long)dk0p*f + 2*(long long)dk0j*f + f*f;
                dE[j]+=delta;
            }
            dE[p]=-olddEp;
            // update C
            for(int k=1;k<n;k++) C[k] += -2*ap*(GET(p+k)+GET(p-k));
            // update R
            for(int m=0;m<=2*n-2;m++){
                if(m==2*p) continue;
                int val=GET(m-p);
                if(val) R[m] += -4*ap*val;
            }
            GET(p)=-ap;
            E += olddEp;
            tabu[p]=(int)(iter+1+tmin+rnd(tmax-tmin+1));
            iter++; totalIter++;
            if(E<runBest){
                runBest=E; lastImp=iter;
                if(E<bestE){
                    bestE=E; for(int i=0;i<n;i++) bestA[i]=GET(i); write_sol(BESTPATH);
                    fprintf(stderr,"iter %lld E %lld score %lld\n",iter,bestE,15842000000LL/bestE); fflush(stderr);
                }
            }
            if(iter-lastImp>stuckLimit) break;
            // periodic self-check
            if((iter & 0xFFFFF)==0 && iter>0){
                long long Ec=energy_full();
                if(Ec!=E){ fprintf(stderr,"ENERGY MISMATCH iter %lld E %lld Ec %lld\n",iter,E,Ec); }
            }
        }
        fprintf(stderr,"run %d runBest %lld global %lld iters %lld\n",run,runBest,bestE,iter); fflush(stderr);
    }
done:
    write_sol(BESTPATH);
    printf("bestE %lld score %lld totalIter %lld runs %d\n",bestE,15842000000LL/bestE,totalIter,run);
    return 0;
}

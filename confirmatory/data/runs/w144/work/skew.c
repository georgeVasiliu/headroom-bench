#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define OFF N
static int b[N];
static int aa[3*N+2];
static int C[N];
static long long E;
static unsigned long long rngstate;
static int bestb[N];
static long long bestE;
static double tlimit,t0;

static inline unsigned long long rnd64(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m); }
static void set_a(int i,int v){ b[i]=v; aa[OFF+i]=v; }
static long long computeE(void){ long long e=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=b[i]*b[i+k];C[k]=c;e+=(long long)c*c;} return e; }
static inline int deltaE(int i){
    const int ai=b[i]; const int *p=aa+OFF+i; int de=0;
    for(int k=1;k<N;k++){ int s=p[-k]+p[k]; int d=-2*ai*s; int c=C[k]; de+=2*c*d+d*d; }
    return de;
}
static void doflip(int i){
    const int ai=b[i]; const int *p=aa+OFF+i;
    for(int k=1;k<N;k++){ int s=p[-k]+p[k]; int d=-2*ai*s; E+=2*(long long)C[k]*d+(long long)d*d; C[k]+=d; }
    set_a(i,-ai);
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void savebest(void){
    FILE *f=fopen("best.txt","w");
    for(int i=0;i<N;i++) fputc(bestb[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static void record(void){
    if(E<bestE){ bestE=E; memcpy(bestb,b,sizeof(b)); savebest(); fprintf(stderr,"E=%lld t=%.1f\n",bestE,now()-t0); }
}
/* skew: free bits f[j]=A[j], j=0..89 ; A[178-j]=(-1)^(89-j) A[j]; b=A[0..177] */
static int mirrorSign(int j){ return ((89-j)&1)? -1: 1; }
static void buildFromFree(int *f){
    for(int j=0;j<90;j++){ b[j]=f[j]; }
    for(int j=0;j<90;j++){ int m=178-j; if(m<178) b[m]=mirrorSign(j)*f[j]; }
    for(int i=0;i<N;i++) aa[OFF+i]=b[i];
    E=computeE();
}
static void readFree(int *f){
    for(int j=0;j<90;j++) f[j]=b[j];
}
/* delta of move j: flips position j and (if j>0) position 178-j */
static inline int moveDelta(int j){
    if(j==0||j==89) return deltaE(j);
    int i1=j,i2=178-j;
    int ai=b[i1],aj=b[i2],k0=i2-i1;
    const int*pi=aa+OFF+i1,*pj=aa+OFF+i2;
    int de=0;
    for(int k=1;k<N;k++){
        int s=ai*(pi[-k]+pi[k])+aj*(pj[-k]+pj[k]);
        de+=4*s*(s-C[k]);
    }
    int g(int t){ return (t>=0&&t<N)?b[t]:0; }
    int s0=ai*(g(i1-k0)+g(i1+k0))+aj*(g(i2-k0)+g(i2+k0));
    de+=8*C[k0]*ai*aj-16*ai*aj*s0+16;
    return de;
}
static inline void applyMove(int j){
    doflip(j);
    if(j>0&&j!=89) doflip(178-j);
}
int main(int argc,char**argv){
    rngstate = argc>1?strtoull(argv[1],0,10):88172645463325252ULL;
    tlimit = argc>2?atof(argv[2]):5.0;
    int tb = argc>3?atoi(argv[3]):15;
    int tr = argc>4?atoi(argv[4]):10;
    long long stag = argc>5?atoll(argv[5]):30000;
    int pertk = argc>6?atoi(argv[6]):4;
    if(rngstate==0) rngstate=12345;
    bestE=1LL<<60;
    FILE *fb=fopen("best.txt","r");
    if(fb){ char s[512]; if(fscanf(fb,"%511s",s)==1 && (int)strlen(s)==N){
        for(int i=0;i<N;i++) b[i]= s[i]=='+'?1:-1;
        for(int i=0;i<N;i++) aa[OFF+i]=b[i];
        E=computeE(); bestE=E; memcpy(bestb,b,sizeof(b));
        fprintf(stderr,"loaded best E=%lld\n",bestE);
    } fclose(fb);}
    t0=now();
    {   /* self test of moveDelta */
        int f0[90]; for(int j=0;j<90;j++) f0[j]=(rnd64()&1)?1:-1; buildFromFree(f0);
        for(int t=0;t<3000;t++){ int j=rndint(90); long long e0=E; int de=moveDelta(j); applyMove(j);
            if(E-e0!=de){ fprintf(stderr,"DELTA BUG j=%d pred=%d act=%lld\n",j,de,E-e0); return 1; } }
        fprintf(stderr,"delta selftest OK\n");
    }
    int tabu[90], f[90];
    long long iter=0,restarts=0;
    int first=1;
    while(now()-t0<tlimit){
        if(first){ for(int j=0;j<90;j++) f[j]=(rnd64()&1)?1:-1; buildFromFree(f); first=0; }
        else { readFree(f); for(int t=0;t<pertk;t++){ int j=rndint(90); f[j]=-f[j]; } buildFromFree(f); }
        restarts++;
        for(int j=0;j<90;j++) tabu[j]=-1;
        long long lastImp=iter;
        while(iter-lastImp<stag){
            if((iter&255)==0 && now()-t0>=tlimit) break;
            iter++;
            int bj=-1,bde=0x7fffffff,cnt=0;
            for(int j=0;j<90;j++){
                int de=moveDelta(j);
                if(iter<tabu[j] && E+de>=bestE) continue;
                if(de<bde){ bde=de; bj=j; cnt=1; }
                else if(de==bde){ cnt++; if(rndint(cnt)==0) bj=j; }
            }
            if(bj<0) break;
            applyMove(bj);
            tabu[bj]=iter+tb+rndint(tr+1);
            if(E<bestE){ record(); lastImp=iter; }
        }
    }
    fprintf(stderr,"final bestE=%lld iters=%lld restarts=%lld\n",bestE,iter,restarts);
    printf("%lld\n",bestE);
    return 0;
}

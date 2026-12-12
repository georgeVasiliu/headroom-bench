#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#ifndef N
#define N 178
#endif

static int a[N+1];
static int C[N];
static long long E;
static long long dE[N+1];
static int tabu[N+1];
static int bestA[N+1];
static long long bestE;
static int H;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void computeC(void){
    E=0;
    for (int k=1;k<N;k++){ int c=0; for (int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static void saveBest(const char*path){
    FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

static inline void deltasGen(void){
    for (int i=1;i<=N;i++){
        int ai=a[i]; long long de=0; int kmax=(i-1>N-i)?i-1:N-i;
        for (int k=1;k<=kmax;k++){
            int s=0; if (i+k<=N) s+=a[i+k]; if (k<i) s+=a[i-k];
            int d=-2*ai*s; int nv=C[k]+d;
            de += (long long)nv*nv-(long long)C[k]*C[k];
        }
        dE[i]=de;
    }
}
static inline void applyGen(int i){
    int ai=a[i]; int kmax=(i-1>N-i)?i-1:N-i;
    for (int k=1;k<=kmax;k++){
        int s=0; if (i+k<=N) s+=a[i+k]; if (k<i) s+=a[i-k];
        C[k] += -2*ai*s;
    }
    E += dE[i]; a[i]=-ai;
}
static inline void deltasSkew(void){
    for (int p=1;p<=H;p++){
        int i=p, j=N+1-p, ai=a[i], aj=a[j]; long long de=0;
        for (int k=1;k<N;k++){
            int s=0,t;
            t=i+k; if (t<=N && t!=j) s+=ai*a[t];
            t=i-k; if (t>=1 && t!=j) s+=a[t]*ai;
            t=j+k; if (t<=N) s+=aj*a[t];
            t=j-k; if (t>=1 && t!=i) s+=a[t]*aj;
            int d=-2*s; int nv=C[k]+d;
            de += (long long)nv*nv-(long long)C[k]*C[k];
        }
        dE[p]=de;
    }
}
static inline void applySkew(int p){
    int i=p, j=N+1-p, ai=a[i], aj=a[j];
    for (int k=1;k<N;k++){
        int s=0,t;
        t=i+k; if (t<=N && t!=j) s+=ai*a[t];
        t=i-k; if (t>=1 && t!=j) s+=a[t]*ai;
        t=j+k; if (t<=N) s+=aj*a[t];
        t=j-k; if (t>=1 && t!=i) s+=a[t]*aj;
        C[k] += -2*s;
    }
    E += dE[p]; a[i]=-ai; a[j]=-aj;
}

/* ---- rank selection for EO ---- */
static double cumP[N+2];
static int idxbuf[N+1];
static double TAU=1.4;
static void buildCum(void){
    double s=0; cumP[0]=0;
    for (int k=1;k<=N;k++){ s+=pow((double)k,-TAU); cumP[k]=s; }
    for (int k=1;k<=N;k++) cumP[k]/=s;
}
static inline int pickRank(int total){
    double u = (double)(rnd()>>11) / 9007199254740992.0;
    /* binary search smallest k with cumP[k]>=u */
    int lo=1,hi=total;
    while(lo<hi){ int mid=(lo+hi)>>1; if (cumP[mid]>=u) hi=mid; else lo=mid+1; }
    return lo;
}
static int cmpD(const void*x,const void*y){
    int p=*(const int*)x, q=*(const int*)y;
    if (dE[p]!=dE[q]) return dE[p]<dE[q]?1:-1; /* descending: worst (largest dE) first */
    return p<q?-1:1;
}

int main(int argc,char**argv){
    /* mode 0=tabu gen, 1=tabu skew, 2=EO gen, 3=EO skew
       args: mode seconds seed outfile [infile] param1 param2 */
    int mode = argc>1?atoi(argv[1]):0;
    double budget = argc>2?atof(argv[2]):10.0;
    rs = argc>3?((unsigned long long)atoll(argv[3])*2654435761ULL+1234567ULL):1234567ULL;
    const char*out = argc>4?argv[4]:"best.txt";
    H=N/2;
    double p1 = argc>6?atof(argv[6]):(mode<2?20.0:1.4);
    double p2 = argc>7?atof(argv[7]):(mode<2?20.0:0.0);
    if (mode>=2){ TAU=p1; }

    if (argc>5 && argv[5][0]!='-'){
        FILE*f=fopen(argv[5],"r");
        if(!f){fprintf(stderr,"cannot open seed\n");return 1;}
        int n=0,ch;
        while((ch=fgetc(f))!=EOF){ if(ch=='+'&&n<N)a[++n]=1; else if(ch=='-'&&n<N)a[++n]=-1; }
        fclose(f);
        for(int i=n+1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    } else {
        for (int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
    }
    if (mode==1||mode==3) for(int i=1;i<=H;i++) a[N+1-i]=((i+1)&1)?a[i]:-a[i];
    computeC();
    memcpy(bestA,a,sizeof(int)*(N+1)); bestE=E;
    fprintf(stderr,"start E=%lld\n",E);
    buildCum();

    double t0=now();
    long long iter=0; long long lastImp=0;
    int total=(mode==1||mode==3)?H:N;
    int tb=(int)p1, tr=(int)p2;
    long long stall = (long long)((argc>8?atof(argv[8]):(mode<2?40.0:2000.0))*N);

    while(1){
        iter++;
        if ((iter&255)==0 && now()-t0>budget) break;
        if (mode<2){
            if (mode==1) deltasSkew(); else deltasGen();
            int bi=-1; long long bv=0;
            for (int i=1;i<=total;i++){
                long long nv=E+dE[i];
                if (tabu[i]>iter && !(nv<bestE)) continue;
                if (bi<0||nv<bv){bv=nv;bi=i;}
            }
            if (bi<0){ for(int i=1;i<=total;i++){long long nv=E+dE[i]; if(bi<0||nv<bv){bv=nv;bi=i;}} }
            if (mode==1) applySkew(bi); else applyGen(bi);
            tabu[bi]=iter+tb+rndint(tr>0?tr:1);
            if (E<bestE){
                bestE=E; memcpy(bestA,a,sizeof(int)*(N+1)); lastImp=iter; saveBest(out);
                fprintf(stderr,"iter %lld E=%lld t=%.1f\n",iter,bestE,now()-t0);
                if(bestE==0)break;
            }
            if (iter-lastImp>stall){
                /* perturb best */
                memcpy(a,bestA,sizeof(int)*(N+1));
                int k = 2+rndint(4+ (int)(0.15*N));
                for (int t=0;t<k;t++){
                    if (mode==1){ int p=1+rndint(H); int i=p,j=N+1-p; a[i]=-a[i]; a[j]=-a[j]; }
                    else { int i=1+rndint(N); a[i]=-a[i]; }
                }
                computeC();
                for(int i=1;i<=N;i++) tabu[i]=0;
                lastImp=iter;
            }
        } else {
            if (mode==3) deltasSkew(); else deltasGen();
            for (int i=1;i<=total;i++) idxbuf[i]=i;
            qsort(idxbuf+1,total,sizeof(int),cmpD);
            int r = pickRank(total);
            int spin = idxbuf[r];
            if (mode==3) applySkew(spin); else applyGen(spin);
            if (E<bestE){
                bestE=E; memcpy(bestA,a,sizeof(int)*(N+1)); lastImp=iter; saveBest(out);
                fprintf(stderr,"iter %lld E=%lld t=%.1f\n",iter,bestE,now()-t0);
                if(bestE==0)break;
            }
            if (iter-lastImp>stall){
                memcpy(a,bestA,sizeof(int)*(N+1));
                int k=2+rndint(4+(int)(0.15*N));
                for(int t=0;t<k;t++){
                    if (mode==3){int p=1+rndint(H);int i=p,j=N+1-p;a[i]=-a[i];a[j]=-a[j];}
                    else {int i=1+rndint(N);a[i]=-a[i];}
                }
                computeC(); lastImp=iter;
            }
        }
    }
    memcpy(a,bestA,sizeof(int)*(N+1));
    saveBest(out);
    fprintf(stderr,"done bestE=%lld iters=%lld\n",bestE,iter);
    printf("bestE %lld\n",bestE);
    return 0;
}

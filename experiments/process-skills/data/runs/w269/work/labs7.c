#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 512
static int n=178;
static int a[MAXN],C[MAXN],B[2*MAXN],R[MAXN],T[MAXN];
static long long E;
static int besta[MAXN];
static long long bestE;
static double cdf[MAXN+2];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}
static inline double rndd(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}

static long long energy_scratch(void){
    long long e=0;
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}
    return e;
}
static void recompute(void){
    E=energy_scratch();
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;}
    C[0]=n;
    for(int p=0;p<=2*n-2;p++){int s=0;for(int u=0;u<n;u++){int v=p-u;if(v>=0&&v<n)s+=a[u]*a[v];}B[p]=s;}
    for(int j=0;j<n;j++){int s=0;for(int k=1;k<n;k++){if(j-k>=0&&j+k<n)s+=a[j-k]*a[j+k];}R[j]=s;}
    for(int j=0;j<n;j++){int s=0;for(int i=0;i<n;i++)if(i!=j){int d=i-j;if(d<0)d=-d;s+=C[d]*a[i];}T[j]=s;}
}
static inline void flipf(int f){
    const int af=a[f];
    const int g=-2*af;
    const int Df = -4*af*T[f] + 4*(n-1) + 8*R[f];
    T[f] += g*n + g*B[2*f] + 4*g + 12*af;
    for(int j=0;j<n;j++) if(j!=f){
        int d=j-f; int ad=d<0?-d:d;
        int idx=2*f-j;
        int x1=(idx>=0&&idx<n)?a[idx]:0;
        T[j] += 2*g*C[ad] + 4*x1 + g*B[j+f] + 8*a[j];
    }
    for(int j=0;j<n;j++) if(j!=f){int idx=2*j-f; if(idx>=0&&idx<n) R[j]-=2*af*a[idx];}
    for(int k=1;k<n;k++){
        int t=0; if(f-k>=0)t+=a[f-k]; if(f+k<n)t+=a[f+k];
        C[k]+=g*t;
    }
    for(int p=0;p<=2*n-2;p++){ if(p!=2*f){int idx=p-f; if(idx>=0&&idx<n) B[p]-=4*af*a[idx];} }
    a[f]=-af;
    E+=Df;
}
static void save_best(const char *fn){
    FILE *f=fopen(fn,"w"); if(!f) return;
    for(int i=0;i<n;i++) fputc(besta[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
}
static int load(const char *fn,int *dst){
    FILE *f=fopen(fn,"r"); if(!f) return 0;
    int i=0,ch;
    while((ch=fgetc(f))!=EOF){ if(ch=='+'){ if(i<n) dst[i++]=1; } else if(ch=='-'){ if(i<n) dst[i++]=-1; } }
    fclose(f); return i==n;
}
static inline int Di(int i){ return -4*a[i]*T[i] + 4*(n-1) + 8*R[i]; }
static long long pairdelta(int i,int j){
    int d=i-j; if(d<0)d=-d;
    int t1=2*i-j,t2=2*j-i; long long r=(long long)Di(i)+Di(j)+16LL*a[i]*a[j]*C[d]+8LL*a[i]*a[j]*B[i+j]-32; if(t1>=0&&t1<n) r-=16LL*a[j]*a[t1]; if(t2>=0&&t2<n) r-=16LL*a[i]*a[t2]; return r;
}
static void polish(void){
    for(;;){
        int bi=-1,bj=-1; long long bd=0;
        for(int i=0;i<n;i++){ int di=Di(i); if(di<bd){bd=di;bi=i;bj=-1;} }
        if(bi>=0){ flipf(bi); continue; }
        for(int i=0;i<n;i++) for(int j=i+1;j<n;j++){
            long long dd=pairdelta(i,j);
            if(dd<bd){bd=dd;bi=i;bj=j;}
        }
        if(bi<0) break;
        flipf(bi); flipf(bj);
    }
}

int main(int argc,char**argv){
    double tlimit = argc>1? atof(argv[1]) : 60.0;
    const char *outfn = argc>2? argv[2] : "best.txt";
    int seed = argc>3? atoi(argv[3]) : 1;
    n = argc>4? atoi(argv[4]) : 178;
    double tau = argc>5? atof(argv[5]) : 1.4;
    rs ^= (unsigned long long)seed*0x9E3779B97F4A7C15ULL;
    if(!rs) rs=123456789ULL;
    /* power law cdf */
    { double Z=0; for(int k=1;k<=n;k++) Z+=pow((double)k,-tau);
      double acc=0; for(int k=1;k<=n;k++){acc+=pow((double)k,-tau)/Z; cdf[k]=acc;} }
    clock_t t0=clock();
    bestE=1LL<<60;
    if(load(outfn,besta)){
        int save[MAXN]; memcpy(save,a,sizeof(a));
        memcpy(a,besta,sizeof(a)); bestE=energy_scratch();
        fprintf(stderr,"loaded best E=%lld\n",bestE);
        memcpy(a,save,sizeof(a));
    }
    long long totiter=0; int run=0;
    while(1){
        run++;
        if(bestE<(1LL<<60) && rnd(100)<60){
            memcpy(a,besta,sizeof(a));
            int k=1+rnd(3+n/8);
            for(int t=0;t<k;t++){int p=rnd(n); a[p]=-a[p];}
            recompute();
        } else {
            for(int i=0;i<n;i++) a[i]= rnd(2)?1:-1;
            recompute();
        }
        if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best(outfn);}
        long long iter=0,lastimp=0;
        long long maxstall = 200000 + (long long)rnd(1800000);
        while(1){
            iter++;
            if((iter&1023)==0){
                if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit){
                    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));save_best(outfn);}
                    goto done;
                }
            }
            /* rank of worst: lambda_i = a_i*T_i (largest = worst) */
            double u=rndd();
            int k=1; while(k<n && cdf[k]<u) k++;
            /* find k-th largest lambda */
            int val[MAXN]; int idx[MAXN]; int cnt=0;
            for(int i=0;i<n;i++){
                int lam=a[i]*T[i];
                if(cnt<k){
                    int p=cnt++;
                    while(p>0 && val[p-1]<lam){val[p]=val[p-1];idx[p]=idx[p-1];p--;}
                    val[p]=lam; idx[p]=i;
                } else if(lam>val[cnt-1]){
                    int p=cnt-1;
                    while(p>0 && val[p-1]<lam){val[p]=val[p-1];idx[p]=idx[p-1];p--;}
                    val[p]=lam; idx[p]=i;
                }
            }
            flipf(idx[k-1]);
            if(E<bestE){
                long long pre=E;
                memcpy(besta,a,sizeof(a));
                polish();
                bestE=E; memcpy(besta,a,sizeof(a)); save_best(outfn);
                lastimp=iter;
                fprintf(stderr,"t=%.2f run=%d iter=%lld E=%lld->%lld tau=%.2f\n",(double)(clock()-t0)/CLOCKS_PER_SEC,run,totiter+iter,pre,bestE,tau);
                if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) goto done;
            }
            if(iter-lastimp>maxstall) break;
        }
        totiter+=iter;
        if((double)(clock()-t0)/CLOCKS_PER_SEC > tlimit) break;
    }
done:
    { long long sc=energy_scratch(); if(sc!=E) fprintf(stderr,"MISMATCH E=%lld scratch=%lld\n",E,sc); }
    fprintf(stderr,"FINAL bestE=%lld iters=%lld\n",bestE,totiter);
    printf("BEST %lld\n",bestE);
    return 0;
}

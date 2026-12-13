#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>
#include <sys/time.h>

#define MAXN 256
static int n;
static int a[MAXN], C[MAXN], T[MAXN], D[MAXN], idx[MAXN];
static long long E, bestE;
static int bestA[MAXN];
static double t0, timelimit;
static double now(void){ struct timeval tv; gettimeofday(&tv,0); return tv.tv_sec+1e-6*tv.tv_usec; }
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xr()>>11)*(1.0/9007199254740992.0); }

static void computeC(void){ E=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }
static void computeT(void){ for(int j=0;j<n;j++){ int t=0; int lim=j<n-1-j?j:n-1-j; for(int k=1;k<=lim;k++) t+=a[j-k]*a[j+k]; T[j]=t; } }
static void computeD(void){
  int base=4*(n-1);
  for(int j=0;j<n;j++){
    int s=0; const int* restrict cp=C; const int* restrict ap=a;
    for(int i=0;i<j;i++) s+=cp[j-i]*ap[i];
    for(int i=j+1;i<n;i++) s+=cp[i-j]*ap[i];
    D[j]=-4*a[j]*s+base+8*T[j];
  }
}
static void flipBit(int p){
  int ap=a[p];
  for(int k=1;k<n;k++){ int s=0,i; i=p-k; if(i>=0)s+=a[i]; i=p+k; if(i<n)s+=a[i]; if(s) C[k]+=-2*ap*s; }
  a[p]=-ap;
  int lo=(p-(n-1)+1)/2; if(lo<0)lo=0; int hi=(p+n-1)/2; if(hi>n-1)hi=n-1;
  for(int j=lo;j<=hi;j++){ if(j==p)continue; int id=2*j-p; if(id<0||id>=n)continue; T[j]+=-2*ap*a[id]; }
}
static long long curE(void){ long long e=0; for(int k=1;k<n;k++) e+=(long long)C[k]*C[k]; return e; }
static long long deltaOne(int p){
  int ap=a[p]; long long d=0;
  for(int k=1;k<n;k++){ int s=0,i; i=p-k; if(i>=0)s+=a[i]; i=p+k; if(i<n)s+=a[i];
    if(s){ int dk=-2*ap*s; d += 2*(long long)C[k]*dk + (long long)dk*dk; } }
  return d;
}
static void saveBest(const char* path){ FILE* f=fopen(path,"w"); for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

int main(int argc,char**argv){
  n=atoi(argv[1]); int alg=atoi(argv[2]); timelimit=atof(argv[3]); rs=strtoull(argv[4],0,10);
  double par=atof(argv[5]); /* SA: T0 ; EO: tau */
  const char* out=argc>6?argv[6]:"best.txt";
  double cool = argc>7? atof(argv[7]) : 0.9999;
  t0=now(); bestE=LLONG_MAX;
  /* init random */
  for(int j=0;j<n;j++) a[j]=(xr()&1)?1:-1;
  computeC(); computeT();
  if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);saveBest(out);}
  long long iter=0;
  if(alg==0){ /* SA with restarts */
    while(now()<t0+timelimit){
      double T=par;
      long long len=(long long)(20.0/cool);
      for(long long s=0;s<len;s++){
        if((s&255)==0 && now()>t0+timelimit) break;
        int p=(int)(xr()%n); long long dl=deltaOne(p); int d=(int)dl;
        if(d<=0 || urand()<exp(-d/T)){ flipBit(p); E=curE(); }
        T*=cool;
        iter++;
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);saveBest(out);}
        if(T<0.05) break;
      }
      /* random restart from best */
      memcpy(a,bestA,sizeof(int)*n); computeC(); computeT();
      int k=1+(int)(xr()%(n/4)); for(int t=0;t<k;t++){int q=(int)(xr()%n); flipBit(q);} E=curE();
    }
  } else { /* EO */
    double tau=par;
    double w[MAXN], cum[MAXN];
    for(int k=1;k<=n;k++) w[k]=pow((double)k,-tau);
    while(now()<t0+timelimit){
      for(int s=0;s<20000;s++){
        computeD();
        /* sort indices by D descending (worst first) */
        for(int i=0;i<n;i++) idx[i]=i;
        for(int i=1;i<n;i++){ int v=idx[i], j=i-1; while(j>=0 && D[idx[j]]<D[v]){ idx[j+1]=idx[j]; j--; } idx[j+1]=v; }
        double c=0; for(int k=1;k<=n;k++){ c+=w[k]; cum[k]=c; }
        double r=urand()*c; int lo=1,hi=n; while(lo<hi){ int mid=(lo+hi)/2; if(cum[mid]<r) lo=mid+1; else hi=mid; }
        int p=idx[lo-1];
        flipBit(p); E=curE();
        iter++;
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);saveBest(out);}
      }
      /* perturb */
      memcpy(a,bestA,sizeof(int)*n); computeC(); computeT();
      int k=1+(int)(xr()%(n/4)); for(int t=0;t<k;t++){int q=(int)(xr()%n); flipBit(q);} E=curE();
    }
  }
  fprintf(stderr,"DONE best=%lld iters=%lld\n",bestE,iter);
  printf("%lld\n",bestE);
  return 0;
}

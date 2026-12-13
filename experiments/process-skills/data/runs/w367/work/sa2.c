#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define MAXN 256
#define OFF 256
static int n=178;
static signed char a[MAXN], ap[1024], besta[MAXN];
static int c[MAXN];
static long long E, bestE=1000000000;
static const char *outpath="/work/best.txt";
static unsigned long long rs;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int m){return (int)(xr()%(unsigned long long)m);}
static inline double urand(void){return (double)(xr()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static void syncpad(void){memset(ap,0,sizeof(ap));for(int i=0;i<n;i++)ap[OFF+i]=a[i];}
static void full_eval(void){for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];c[k]=s;}
 long long e=0;for(int k=1;k<n;k++)e+=(long long)c[k]*c[k];E=e;syncpad();}
static inline int calcDE(int i){int ai=ap[OFF+i];const signed char*p1=ap+OFF+i,*p2=ap+OFF+i;int d=0;
 for(int k=1;k<n;k++){int nc=c[k]-2*ai*(p1[k]+p2[-k]);d+=nc*nc-c[k]*c[k];}return d;}
static inline void applyFlip(int i,int dE){int ai=ap[OFF+i];const signed char*p1=ap+OFF+i,*p2=ap+OFF+i;
 for(int k=1;k<n;k++)c[k]-=2*ai*(p1[k]+p2[-k]);a[i]=-ai;ap[OFF+i]=-ai;E+=dE;}
static void saveBest(void){FILE*f=fopen(outpath,"w");if(!f)return;for(int i=0;i<n;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static inline void offerBest(void){if(E<bestE){bestE=E;memcpy(besta,a,n);saveBest();fprintf(stderr,"BEST E=%lld\n",bestE);fflush(stderr);}}
int main(int argc,char**argv){
  double total=argc>1?atof(argv[1]):10.0; rs=argc>2?strtoull(argv[2],0,10):1; if(!rs)rs=7;
  double T0=argc>3?atof(argv[3]):250.0, T1=argc>4?atof(argv[4]):5.0;
  int ncyc=argc>5?atoi(argv[5]):5;
  if(argc>6)outpath=argv[6];
  FILE*f=fopen(argv[7]?argv[7]:"/work/best.txt","r");
  int i=0,ch; while((ch=fgetc(f))!=EOF&&i<n){ if(ch=='+'){a[i++]=1;} else if(ch=='-'){a[i++]=-1;} }
  fclose(f); full_eval(); offerBest();
  double t0=now(), tlim=t0+total, per=total/ncyc;
  for(int cy=0;cy<ncyc;cy++){
    /* restart from best with small perturbation */
    memcpy(a,besta,n); int k=rndi(4); for(int t=0;t<k;t++){int j=rndi(n);a[j]=-a[j];} full_eval();
    double s0=t0+cy*per,s1=s0+per; if(s1>tlim)s1=tlim;
    double lnr=log(T1/T0); long long cnt=0;
    for(;;){ if((cnt&255)==0){ double el=now(); if(el>=s1)break; double T=T0*exp(lnr*(el-s0)/(s1-s0));
        for(int b=0;b<256;b++){int j=rndi(n);int d=calcDE(j); if(d<=0||urand()<exp(-(double)d/T)){applyFlip(j,d);offerBest();}}
        cnt+=256; } }
    fprintf(stderr,"cycle %d E=%lld best=%lld\n",cy,E,bestE);
  }
  printf("%lld\n",bestE); return 0;
}

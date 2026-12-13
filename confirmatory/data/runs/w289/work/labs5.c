#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <time.h>
#include <sys/time.h>
#define MAXN 256
#define HSIZE (1<<17)
static int n;
static int a[MAXN],C[MAXN],T[MAXN],D[MAXN],tabuUntil[MAXN];
static long long E,bestE; static int bestA[MAXN];
static unsigned long long zob[MAXN];
static unsigned long long ht[HSIZE];
static unsigned long long fp;
static double t0,timelimit;
static double now(void){struct timeval tv;gettimeofday(&tv,0);return tv.tv_sec+1e-6*tv.tv_usec;}
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void computeC(void){E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static void computeT(void){for(int j=0;j<n;j++){int t=0;int lim=j<n-1-j?j:n-1-j;for(int k=1;k<=lim;k++)t+=a[j-k]*a[j+k];T[j]=t;}}
static void computeD(void){
  int base=4*(n-1);
  for(int j=0;j<n;j++){
    int s=0;const int* restrict cp=C;const int* restrict ap=a;
    for(int i=0;i<j;i++)s+=cp[j-i]*ap[i];
    for(int i=j+1;i<n;i++)s+=cp[i-j]*ap[i];
    D[j]=-4*a[j]*s+base+8*T[j];
  }
}
static void flipBit(int p){
  int ap=a[p];
  for(int k=1;k<n;k++){int s=0,i;i=p-k;if(i>=0)s+=a[i];i=p+k;if(i<n)s+=a[i];if(s)C[k]+=-2*ap*s;}
  a[p]=-ap;
  int lo=(p-(n-1)+1)/2;if(lo<0)lo=0;int hi=(p+n-1)/2;if(hi>n-1)hi=n-1;
  for(int j=lo;j<=hi;j++){if(j==p)continue;int id=2*j-p;if(id<0||id>=n)continue;T[j]+=-2*ap*a[id];}
}
static long long curE(void){long long e=0;for(int k=1;k<n;k++)e+=(long long)C[k]*C[k];return e;}
static void setFp(void){fp=0;for(int i=0;i<n;i++)if(a[i]<0)fp^=zob[i];}
static inline int hget(unsigned long long x){
  unsigned h=(unsigned)(x*0x9E3779B97F4A7C15ULL>>47)&(HSIZE-1);
  for(int t=0;t<64;t++){unsigned long long v=ht[h];if(v==0||v==x)return v==x?1:0;h=(h+1)&(HSIZE-1);}return 0;
}
static inline void hput(unsigned long long x){
  unsigned h=(unsigned)(x*0x9E3779B97F4A7C15ULL>>47)&(HSIZE-1);
  for(int t=0;t<64;t++){if(ht[h]==0){ht[h]=x;return;}h=(h+1)&(HSIZE-1);}
}
static void hclear(void){memset(ht,0,sizeof(ht));}
static void saveBest(const char* path){FILE* f=fopen(path,"w");for(int i=0;i<n;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}

int main(int argc,char**argv){
  n=atoi(argv[1]);timelimit=atof(argv[2]);rs=strtoull(argv[3],0,10);
  int tmin=atoi(argv[4]),tspan=atoi(argv[5]);
  long long stallLimit=atoll(argv[6]);
  const char* out=argc>7?argv[7]:"best.txt";
  int pert=argc>8?atoi(argv[8]):4;
  int useSAW=argc>9?atoi(argv[9]):1;
  const char* startf=argc>10?argv[10]:"";
  for(int i=0;i<n;i++){zob[i]=xr();}
  t0=now();bestE=LLONG_MAX;
  int haveStart=0;int startA[MAXN];
  if(startf[0]){FILE*f=fopen(startf,"r");if(f){char buf[1000];int k=0,ch;while((ch=fgetc(f))!=EOF&&k<n){if(ch=='+')startA[k++]=1;else if(ch=='-')startA[k++]=-1;}fclose(f);if(k==n)haveStart=1;}}
  int first=1;
  while(now()<t0+timelimit){
    if(haveStart&&first){memcpy(a,startA,sizeof(int)*n);first=0;}
    else if(bestE<LLONG_MAX){
      memcpy(a,bestA,sizeof(int)*n);
      for(int t=0;t<pert;t++){int q=(int)(xr()%n);a[q]=-a[q];}
    } else {for(int i=0;i<n;i++)a[i]=(xr()&1)?1:-1;}
    computeC();computeT();setFp();hclear();
    for(int m=0;m<n;m++)tabuUntil[m]=0;
    long long iter=0,stall=0;
    while(1){
      if((iter&255)==0&&now()>t0+timelimit)break;
      computeD();
      int bestm=-1;long long bestD=LLONG_MAX;
      for(int m=0;m<n;m++){
        long long d=D[m];
        if(tabuUntil[m]>iter&&!(E+d<bestE))continue;
        if(useSAW&&hget(fp^zob[m]))continue;
        if(d<bestD||(d==bestD&&(xr()&1))){bestD=d;bestm=m;}
      }
      if(bestm<0){
        if(useSAW){hclear();hput(fp);continue;}
        bestm=(int)(xr()%n);
      }
      hput(fp);
      flipBit(bestm);E=curE();fp^=zob[bestm];
      tabuUntil[bestm]=iter+tmin+(int)(xr()%tspan);
      iter++;
      if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*n);saveBest(out);stall=0;}
      else{stall++;if(stall>stallLimit)break;}
    }
  }
  fprintf(stderr,"DONE best=%lld\n",bestE);
  printf("%lld\n",bestE);
  return 0;
}

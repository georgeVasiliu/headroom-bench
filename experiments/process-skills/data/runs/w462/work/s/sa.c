#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#define N 178
static signed char a[N]; static int C[N]; static long E;
static unsigned long long rs;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static long recompute(void){long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}return e;}
static inline int delta(int j){
  int m=j<N-1-j?j:N-1-j,g=0,c2=0,k;
  for(k=1;k<=m;k++){int x=a[j-k],y=a[j+k];g+=C[k]*(x+y);c2+=(x==y);}
  if(j>m){for(k=m+1;k<=j;k++)g+=C[k]*a[j-k];}else{for(k=m+1;k<N-j;k++)g+=C[k]*a[j+k];}
  return -4*a[j]*g+16*c2+4*(j>m?2*j-(N-1):(N-1)-2*j);
}
static inline void apply(int j,int dj){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];C[k]+=-2*aj*s;}a[j]=-aj;E+=dj;}
static signed char best_a[N]; static long bestE;
static void save(void){FILE*f=fopen("/work/solution.txt","w");for(int i=0;i<N;i++)fputc(best_a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
 f=fopen("/work/s/best.txt","w");for(int i=0;i<N;i++)fputc(best_a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static double urand(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  double tlim=argc>1?atof(argv[1]):5.0;
  long seed=argc>2?atol(argv[2]):1;
  double T0=argc>3?atof(argv[3]):30.0, T1=argc>4?atof(argv[4]):0.5;
  long perrun=argc>5?atol(argv[5]):2000000;
  rs=(unsigned long long)seed*88172645463325252ULL+12345ULL; if(!rs)rs=1;
  bestE=1L<<50; clock_t t0=clock(); long total=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; E=recompute();
    for(long t=0;t<perrun;t++){
      double T=T0*pow(T1/T0,(double)t/perrun);
      int j=(int)(rnd()%N); int d=delta(j);
      if(d<=0||urand()<exp(-d/T)){apply(j,d); if(E<bestE){bestE=E;memcpy(best_a,a,sizeof a);save();}}
      if(((t&4095)==0)&&((double)(clock()-t0)/CLOCKS_PER_SEC>tlim))break;
    }
    total+=perrun;
    printf("run done bestE=%ld E=%ld tot=%ld\n",bestE,E,total);fflush(stdout);
  }
  printf("BEST E=%ld score=%lld\n",bestE,(long long)(15842000000LL/bestE));
  return 0;}

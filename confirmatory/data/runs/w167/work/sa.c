#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#include <math.h>
#define N 178
#define MAXEXT (4*N+10)
static int a[N], C[N], bestA[N];
static int aext[MAXEXT];
static long long bestE;
static uint64_t rngstate;
static clock_t tstart;
static double timelimit;
static inline uint64_t rnd64(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(rnd64()%(uint64_t)n);}
static inline double rnd01(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static void save_best(void){FILE*f=fopen("/work/best.txt","w");if(!f)return;for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);FILE*g=fopen("/work/bestE.txt","w");if(g){fprintf(g,"%lld\n",bestE);fclose(g);}}
static long long energy(int*arr){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=arr[i]*arr[i+k];E+=(long long)c*c;}return E;}
static void setup_ext(void){for(int i=0;i<MAXEXT;i++)aext[i]=0;for(int i=0;i<N;i++)aext[i+2*N]=a[i];}
static void compute_C(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
static inline long long deltaE(int j){int aj=a[j];int base=j+2*N;long long dE=0;for(int k=1;k<N;k++){int t=aext[base+k]+aext[base-k];int dC=-2*aj*t;dE+=2LL*C[k]*dC+(long long)dC*dC;}return dE;}
static inline void apply_flip(int j){int aj=a[j];int base=j+2*N;for(int k=1;k<N;k++){int t=aext[base+k]+aext[base-k];C[k]+=-2*aj*t;}a[j]=-aj;}
int main(int argc,char**argv){
 timelimit=argc>1?atof(argv[1]):20.0;
 double T0=argc>2?atof(argv[2]):100.0;
 double T1=argc>3?atof(argv[3]):0.05;
 long long steps=argc>4?atoll(argv[4]):2000000LL;
 rngstate=argc>5?strtoull(argv[5],0,10):123456789ULL; if(!rngstate)rngstate=88172645463325252ULL;
 tstart=clock(); bestE=1000000000000LL;
 for(int i=0;i<N;i++)a[i]=(rnd64()&1)?1:-1;
 compute_C(); long long E=energy(a); memcpy(bestA,a,sizeof(a));bestE=E;save_best();
 long long total=0; int restarts=0;
 while((double)(clock()-tstart)/CLOCKS_PER_SEC<timelimit){
   restarts++;
   if(restarts==1 || (rnd64()%3)!=0){for(int i=0;i<N;i++)a[i]=(rnd64()&1)?1:-1;}
   else {memcpy(a,bestA,sizeof(a));int np=2+rndint(8);for(int p=0;p<np;p++){int j=rndint(N);a[j]=-a[j];}}
   compute_C(); E=energy(a); if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
   long long runsteps = steps;
   for(long long s=0;s<runsteps;s++){
     if((s&1023)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC>=timelimit) break;
     double frac=(double)s/(double)runsteps;
     double T=T0*pow(T1/T0,frac);
     int j=rndint(N);
     setup_ext();
     long long dE=deltaE(j);
     int accept=0;
     if(dE<=0) accept=1;
     else if(T>1e-9 && rnd01() < exp(-(double)dE/T)) accept=1;
     if(accept){
       apply_flip(j); E+=dE; total++;
       if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
     }
   }
 }
 printf("FINAL E=%lld F=%.4f time=%.2f restarts=%d accepted=%lld\n",bestE,31684.0/(2.0*bestE),(double)(clock()-tstart)/CLOCKS_PER_SEC,restarts,total);
 for(int i=0;i<N;i++)putchar(bestA[i]>0?'+':'-');putchar('\n');
 return 0;
}

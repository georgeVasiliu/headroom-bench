#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
static int a[N],C[N],E;
static unsigned long long rs;
static inline unsigned long long xrand(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xrand()%(unsigned)n);}
static inline double urand(){return (xrand()>>11)*(1.0/9007199254740992.0);}
static void recompute(){E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}}
static inline int delta(int j){int aj=a[j];long long d=0;for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=a[j+k];if(j-k>=0)s+=a[j-k];int dc=-2*aj*s;d+=2*(long long)C[k]*dc+(long long)dc*dc;}return (int)d;}
static inline void flip(int j){int aj=a[j];for(int k=1;k<N;k++){int s=0;if(j+k<N)s+=a[j+k];if(j-k>=0)s+=a[j-k];int dc=-2*aj*s;E+=2*C[k]*dc+dc*dc;C[k]+=dc;}a[j]=-aj;}
static void savebest(const char*fn,int*a){FILE*f=fopen(fn,"w");for(int i=0;i<N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):10.0; const char*out=argc>2?argv[2]:"best.txt";
 rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
 double T0=argc>4?atof(argv[4]):20.0, Tf=argc>5?atof(argv[5]):0.5;
 long propp=argc>6?atol(argv[6]):2000000;
 clock_t start=clock();
 int bestE=1<<30,besta[N];
 long long cycles=0;
 while((double)(clock()-start)/CLOCKS_PER_SEC<limit){
  for(int i=0;i<N;i++)a[i]=(rnd(2)?1:-1); a[0]=1; recompute();
  if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest(out,besta);}
  int curE=E;
  for(long p=0;p<propp;p++){
   double frac=(double)p/propp;
   double T=T0*pow(Tf/T0,frac);
   int j=rnd(N);
   int d=delta(j);
   if(d<=0 || urand()<exp(-d/T)){flip(j);curE+=d;if(curE<bestE){bestE=curE;memcpy(besta,a,sizeof(a));savebest(out,besta);fprintf(stderr,"cycle %lld p %ld E=%d\n",cycles,p,bestE);fflush(stderr);}}
   if((double)(clock()-start)/CLOCKS_PER_SEC>limit) break;
  }
  cycles++;
 }
 fprintf(stderr,"done cycles=%lld bestE=%d\n",cycles,bestE);
 memcpy(a,besta,sizeof(a));savebest(out,a);printf("%d\n",bestE);return 0;
}

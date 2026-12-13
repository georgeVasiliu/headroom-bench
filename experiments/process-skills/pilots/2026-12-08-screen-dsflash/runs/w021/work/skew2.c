#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define M 177
#define N (M-1)
#define NV ((M+1)/2)  /* 89 free vars */
static int a[M],C[M],E;
static unsigned long long rs;
static inline unsigned long long xrand(){unsigned long long x=rs;x^=x<<13;x^=x>>7;x^=x<<17;rs=x;return x;}
static inline int rnd(int n){return (int)(xrand()%(unsigned)n);}
static inline double urand(){return (xrand()>>11)*(1.0/9007199254740992.0);}
static void build(){for(int i=0;i<NV;i++){a[N-i]= ((i&1)?-a[i]:a[i]);}}
static void recompute(){E=0;for(int k=1;k<M;k++){int c=0;for(int i=0;i+k<M;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;}}
/* delta for compound flip at i and n-i */
static inline int delta2(int i){
 int j=N-i; int ai=a[i],aj=a[j];
 long long d=0;
 for(int k=1;k<M;k++){
   int s1=0; if(i+k<M)s1+=a[i+k]; if(i-k>=0)s1+=a[i-k];
   int dc=-2*ai*s1;
   if(j>=0 && j!=i){
     int s2=0; if(j+k<M)s2+=a[j+k]; if(j-k>=0)s2+=a[j-k];
     dc += -2*aj*s2;
   }
   d+=2*(long long)C[k]*dc+(long long)dc*dc;
 }
 return (int)d;
}
static inline void flip2(int i){
 int j=N-i; int ai=a[i],aj=a[j];
 for(int k=1;k<M;k++){
   int s1=0; if(i+k<M)s1+=a[i+k]; if(i-k>=0)s1+=a[i-k];
   int dc=-2*ai*s1;
   if(j>=0 && j!=i){int s2=0; if(j+k<M)s2+=a[j+k]; if(j-k>=0)s2+=a[j-k]; dc += -2*aj*s2;}
   E+=2*C[k]*dc+dc*dc; C[k]+=dc;
 }
 a[i]=-ai; if(j>=0 && j!=i)a[j]=-aj;
}
static void savebest(const char*fn,int*a){FILE*f=fopen(fn,"w");for(int i=0;i<M;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
 double limit=argc>1?atof(argv[1]):10.0; const char*out=argc>2?argv[2]:"skewbest.txt";
 rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
 int maxiter=argc>4?atoi(argv[4]):20000;
 clock_t start=clock();
 int bestE=1<<30,besta[M];
 long long restarts=0;
 while((double)(clock()-start)/CLOCKS_PER_SEC<limit){
  for(int i=0;i<NV;i++)a[i]=(rnd(2)?1:-1); build(); a[0]=1; build(); recompute();
  int tabu[NV]; for(int i=0;i<NV;i++)tabu[i]=0;
  int curE=E,localBest=E,noimp=0;
  for(int it=1;it<=maxiter;it++){
   int bi=-1,bd=1<<30;
   for(int i=0;i<NV;i++){
    int d=delta2(i);
    if(tabu[i]>it && !(curE+d<bestE)) continue;
    if(d<bd){bd=d;bi=i;}
   }
   if(bi<0)break;
   flip2(bi); curE+=bd; tabu[bi]=it+5+rnd(10);
   if(curE<localBest){localBest=curE;noimp=0;}else noimp++;
   if(curE<bestE){bestE=curE;memcpy(besta,a,sizeof(a));savebest(out,besta);fprintf(stderr,"it %d rst %lld E=%d\n",it,restarts,bestE);fflush(stderr);}
   if(noimp>maxiter/2)break;
  }
  restarts++;
 }
 fprintf(stderr,"done restarts=%lld bestE=%d\n",restarts,bestE);
 memcpy(a,besta,sizeof(a));savebest(out,a);printf("%d\n",bestE);return 0;
}

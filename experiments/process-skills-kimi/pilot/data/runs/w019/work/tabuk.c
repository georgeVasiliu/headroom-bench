#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 178
static int8_t a[N],besta[N];
static int c[N],tabu[N];
static long E,bestE=LONG_MAX;
static uint64_t rs=0x123456789abcdefULL;
static inline uint64_t rng(void){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;return rs=x;}
static inline uint32_t rnd(void){return rng()>>32;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static long energy(void){long e=0;for(int k=1;k<N;k++){int s=0;for(int i=0;i<N-k;i++)s+=a[i]*a[i+k];c[k]=s;e+=(long)s*s;}return e;}
static inline int delta(int p){
 int h=0,ap=a[p],cross=0;
 for(int q=0;q<p;q++)h+=a[q]*c[p-q];
 for(int q=p+1;q<N;q++)h+=a[q]*c[q-p];
 for(int k=1;k<=p&&p+k<N;k++)cross+=a[p-k]*a[p+k];
 return 4*(N-1-ap*h)+8*cross;
}
static inline void flip(int p){int ap=a[p];for(int q=0;q<p;q++)c[p-q]-=2*ap*a[q];for(int q=p+1;q<N;q++)c[q-p]-=2*ap*a[q];a[p]=-ap;}
static void save(void){FILE*f=fopen("candidate2.txt","w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);f=fopen("best2.txt","w");fprintf(f,"%ld\n",bestE);fclose(f);}
static void load(void){FILE*f=fopen("solution.txt","r");if(!f)return;int ch,n=0;while((ch=fgetc(f))!=EOF&&n<N)if(ch=='+'||ch=='-')a[n++]=(ch=='+')?1:-1;fclose(f);if(n==N){E=energy();bestE=E;memcpy(besta,a,N);fprintf(stderr,"loaded %ld\n",E);}}
static void check(void){if(E<bestE){bestE=E;memcpy(besta,a,N);save();fprintf(stderr,"BEST %ld t %.2f\n",bestE,now());fflush(stderr);}}
int main(int ac,char**av){
 double secs=ac>1?atof(av[1]):30;int maxiter=ac>2?atoi(av[2]):50000;int tmin=ac>3?atoi(av[3]):5,tspan=ac>4?atoi(av[4]):15;if(ac>5)rs=strtoull(av[5],0,10);int nk=ac>6?atoi(av[6]):12;
 load();double start=now(),end=start+secs;long iters=0;int runs=0;
 while(now()<end){
  memcpy(a,besta,N);E=energy();for(int j=0;j<nk;j++){int p=rnd()%N,d=delta(p);flip(p);E+=d;}memset(tabu,0,sizeof(tabu));runs++;
  long runbest=E;int last=0;
  for(int it=1;it<=maxiter;it++){
   int bd=INT_MAX,bp=-1,ties=0;
   for(int p=0;p<N;p++){
    int d=delta(p);
    if(tabu[p]>it && E+d>=bestE)continue;
    if(d<bd){bd=d;bp=p;ties=1;}
    else if(d==bd && rnd()%(++ties)==0)bp=p;
   }
   if(bp<0)bp=rnd()%N,bd=delta(bp);
   flip(bp);E+=bd;tabu[bp]=it+tmin+(int)(rnd()%tspan);iters++;
   if(E<runbest){runbest=E;last=it;}
   check();
   if(it-last>20000)break;
   if((it&255)==0&&now()>end)break;
  }
  fprintf(stderr,"run %d it %d runbest %ld global %ld elapsed %.1f\n",runs,maxiter,runbest,bestE,now()-start);
 }
 fprintf(stderr,"DONE best %ld runs %d iters %ld\n",bestE,runs,iters);
}

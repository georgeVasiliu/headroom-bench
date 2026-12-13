#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 178
static int8_t a[N],besta[N],locala[N];
static int c[N];
static long E,bestE=LONG_MAX;
static uint64_t rs=0x98abcd1345ef671ULL;
static inline uint64_t rng(void){uint64_t x=rs;x^=x<<13;x^=x>>7;x^=x<<17;return rs=x;}
static inline uint32_t rnd(void){return rng()>>32;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static long energy(void){long e=0;for(int k=1;k<N;k++){int s=0;for(int i=0;i<N-k;i++)s+=a[i]*a[i+k];c[k]=s;e+=(long)s*s;}return e;}
static inline int delta(int p){int h=0,ap=a[p],cross=0;for(int q=0;q<p;q++)h+=a[q]*c[p-q];for(int q=p+1;q<N;q++)h+=a[q]*c[q-p];for(int k=1;k<=p&&p+k<N;k++)cross+=a[p-k]*a[p+k];return 4*(N-1-ap*h)+8*cross;}
static inline void flip(int p){int ap=a[p];for(int q=0;q<p;q++)c[p-q]-=2*ap*a[q];for(int q=p+1;q<N;q++)c[q-p]-=2*ap*a[q];a[p]=-ap;}
static void save(void){FILE*f=fopen("candidate3.txt","w");for(int i=0;i<N;i++)fputc(besta[i]>0?'+':'-',f);fputc('\n',f);fclose(f);f=fopen("best3.txt","w");fprintf(f,"%ld\n",bestE);fclose(f);}
static void load(void){FILE*f=fopen("solution.txt","r");if(!f)return;int ch,n=0;while((ch=fgetc(f))!=EOF&&n<N)if(ch=='+'||ch=='-')a[n++]=(ch=='+')?1:-1;fclose(f);if(n==N){E=energy();bestE=E;memcpy(besta,a,N);fprintf(stderr,"loaded %ld\n",E);}}
static void check(void){if(E<bestE){bestE=E;memcpy(besta,a,N);save();fprintf(stderr,"BEST %ld t %.2f\n",bestE,now());fflush(stderr);}}
static void descend(void){
 while(1){int bd=0,bp=-1,ties=0;for(int p=0;p<N;p++){int d=delta(p);if(d<bd){bd=d;bp=p;ties=1;}else if(d==bd&&d<0&&rnd()%(++ties)==0)bp=p;}if(bp<0)break;flip(bp);E+=bd;}
 check();
}
static int pairdescent(void){
 int total=0;
 while(1){
  int bd=0,bp=-1,bq=-1;
  for(int p=0;p<N-1;p++){
   int dp=delta(p);flip(p);
   for(int q=p+1;q<N;q++){int d=dp+delta(q);if(d<bd){bd=d;bp=p;bq=q;}}
   flip(p);
  }
  if(bp<0)break;
  int d1=delta(bp);flip(bp);int d2=delta(bq);flip(bq);E+=d1+d2;total++;
  if(E+d1*0!=E){fprintf(stderr,"pair error\n");exit(1);}
  descend();
  if(now()>0 && total>10000)break;
 }
 return total;
}
static void kick(int k){for(int j=0;j<k;j++){int p=rnd()%N;int d=delta(p);flip(p);E+=d;}}
int main(int ac,char**av){
 double secs=ac>1?atof(av[1]):30;int kmin=ac>2?atoi(av[2]):2,kspan=ac>3?atoi(av[3]):8;if(ac>4)rs=strtoull(av[4],0,10);
 load();double start=now(),end=start+secs;int runs=0,steps=0;long localbest=LONG_MAX;
 memcpy(a,besta,N);E=energy();descend();pairdescent();localbest=E;memcpy(locala,a,N);check();save();fprintf(stderr,"initial polished %ld\n",E);
 while(now()<end){
  if(steps%100==99 || E>localbest+400){memcpy(a,locala,N);E=energy();kick(N/4);descend();pairdescent();localbest=E;memcpy(locala,a,N);runs++;}
  else {
   if(E<localbest){localbest=E;memcpy(locala,a,N);}
   else if(E>localbest){memcpy(a,locala,N);E=energy();}
   kick(kmin+rnd()%kspan);descend();pairdescent();
  }
  steps++;check();
  if(steps%10==0)fprintf(stderr,"steps %d restarts %d local %ld global %ld elapsed %.1f\n",steps,runs,localbest,bestE,now()-start);
 }
 fprintf(stderr,"DONE best %ld steps %d restarts %d\n",bestE,steps,runs);
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#define N 178
#define OFF N
#define ASZ (3*N+10)
static int a[N], C[N], bestA[N], dE[N];
static int aext[ASZ];
static long long bestE;
static uint64_t rngstate;
static clock_t tstart;
static double timelimit;
static inline uint64_t rnd64(void){uint64_t x=rngstate;x^=x<<13;x^=x>>7;x^=x<<17;rngstate=x;return x;}
static inline int rndint(int n){return (int)(rnd64()%(uint64_t)n);}
static void save_best(void){FILE*f=fopen("/work/best.txt","w");if(!f)return;for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);FILE*g=fopen("/work/bestE.txt","w");if(g){fprintf(g,"%lld\n",bestE);fclose(g);}}
static long long energy(int*arr){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=arr[i]*arr[i+k];E+=(long long)c*c;}return E;}
static void setup_ext(void){for(int i=0;i<ASZ;i++)aext[i]=0;for(int i=0;i<N;i++)aext[OFF+i]=a[i];}
static void compute_C(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
static void eval_all(void){
  for(int j=0;j<N;j++)dE[j]=0;
  for(int k=1;k<N;k++){
    int Ck=C[k];
    const int *p1=aext+OFF+k;
    const int *p2=aext+OFF-k;
    for(int j=0;j<N;j++){
      int t=p1[j]+p2[j];
      int dc=-2*a[j]*t;
      dE[j] += 2*Ck*dc + dc*dc;
    }
  }
}
static inline void apply_flip(int j){
  int aj=a[j];
  const int *p1=aext+OFF+j;
  const int *p2=aext+OFF-j;
  for(int k=1;k<N;k++){
    int t=p1[k]+p2[-k];
    C[k] += -2*aj*t;
  }
  a[j]=-aj; aext[OFF+j]=a[j];
}
static int read_best(void){FILE*f=fopen("/work/best.txt","r");if(!f)return 0;int n=0,ch;while((ch=fgetc(f))!=EOF&&n<N){if(ch=='+')bestA[n++]=1;else if(ch=='-')bestA[n++]=-1;}fclose(f);return n==N;}
int main(int argc,char**argv){
 timelimit=argc>1?atof(argv[1]):20.0;
 int tbase=argc>2?atoi(argv[2]):15;
 int stall=argc>3?atoi(argv[3]):50000;
 rngstate=argc>4?strtoull(argv[4],0,10):123456789ULL; if(!rngstate)rngstate=88172645463325252ULL;
 tstart=clock();
 if(read_best()){bestE=energy(bestA);} else {for(int i=0;i<N;i++)bestA[i]=(rnd64()&1)?1:-1;bestE=energy(bestA);}
 save_best();
 long long total=0; int restarts=0;
 while((double)(clock()-tstart)/CLOCKS_PER_SEC<timelimit){
   restarts++;
   if(restarts>1 && (rnd64()%3)!=0){
     memcpy(a,bestA,sizeof(a));
     int np=1+rndint(12);
     for(int p=0;p<np;p++){int j=rndint(N);a[j]=-a[j];}
   } else {
     for(int i=0;i<N;i++)a[i]=(rnd64()&1)?1:-1;
   }
   compute_C(); long long E=energy(a);
   if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
   int tabu[N]; for(int i=0;i<N;i++)tabu[i]=0;
   int tenure=tbase+rndint(10);
   long long last_improve=0; long long runbest=E;
   for(long long iter=1;;iter++){
     if((iter&1023)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC>=timelimit) break;
     setup_ext();
     eval_all();
     int bestj=-1; long long bestval=0;
     for(int j=0;j<N;j++){
       long long val=E+dE[j];
       if(tabu[j]>iter && val>=bestE) continue;
       if(bestj<0||val<bestval){bestval=val;bestj=j;}
     }
     if(bestj<0){bestj=rndint(N);bestval=E+dE[bestj];}
     apply_flip(bestj); E=bestval; total++;
     tabu[bestj]=iter+tenure+rndint(7);
     if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
     if(E<runbest){runbest=E;last_improve=iter;}
     if(iter-last_improve>stall) break;
   }
 }
 printf("FINAL E=%lld F=%.4f time=%.2f restarts=%d iters=%lld\n",bestE,31684.0/(2.0*bestE),(double)(clock()-tstart)/CLOCKS_PER_SEC,restarts,total);
 for(int i=0;i<N;i++)putchar(bestA[i]>0?'+':'-');putchar('\n');
 return 0;
}

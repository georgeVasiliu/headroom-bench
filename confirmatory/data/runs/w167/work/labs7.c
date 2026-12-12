#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <stdint.h>
#define N 178
#define OFF N
#define ASZ (3*N+10)
static int a[N], C[N], bestA[N], curA[N], dE[N];
static int aext[ASZ];
static long long bestE, curE;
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
  for(int k=1;k<N;k++){
    int t=aext[OFF+j+k]+aext[OFF+j-k];
    C[k] += -2*aj*t;
  }
  a[j]=-aj; aext[OFF+j]=a[j];
}
static int read_best(void){FILE*f=fopen("/work/best.txt","r");if(!f)return 0;int n=0,ch;while((ch=fgetc(f))!=EOF&&n<N){if(ch=='+')bestA[n++]=1;else if(ch=='-')bestA[n++]=-1;}fclose(f);return n==N;}
int main(int argc,char**argv){
 timelimit=argc>1?atof(argv[1]):20.0;
 rngstate=argc>2?strtoull(argv[2],0,10):123456789ULL; if(!rngstate)rngstate=88172645463325252ULL;
 tstart=clock();
 if(read_best()){bestE=energy(bestA);} else {for(int i=0;i<N;i++)bestA[i]=(rnd64()&1)?1:-1;bestE=energy(bestA);}
 save_best(); memcpy(curA,bestA,sizeof(a)); curE=bestE;
 long long trials=0, steps=0;
 while((double)(clock()-tstart)/CLOCKS_PER_SEC<timelimit){
   trials++;
   // kick from current or best
   if((rnd64()%10)==0) memcpy(a,bestA,sizeof(a));
   else memcpy(a,curA,sizeof(a));
   int k;
   if((rnd64()%4)==0) k=2+rndint(4);
   else k=4+rndint(20);
   for(int p=0;p<k;p++){int j=rndint(N); a[j]=-a[j];}
   compute_C(); long long E=energy(a);
   // steepest descent
   for(;;){
     if((steps&255)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC>=timelimit) break;
     setup_ext(); eval_all();
     int bj=-1; long long bd=0;
     for(int j=0;j<N;j++){ if(dE[j]<bd){bd=dE[j];bj=j;} }
     if(bj<0) break;
     apply_flip(bj); E+=bd; steps++;
   }
   if(E<bestE){bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); memcpy(curA,a,sizeof(a)); curE=E;}
   else if(E < bestE + 300 && (rnd64()%3)!=0){ memcpy(curA,a,sizeof(a)); curE=E; }
   if((rnd64()%2000)==0){ memcpy(curA,bestA,sizeof(a)); curE=bestE; }
 }
 printf("FINAL E=%lld F=%.4f time=%.2f trials=%lld steps=%lld\n",bestE,31684.0/(2.0*bestE),(double)(clock()-tstart)/CLOCKS_PER_SEC,trials,steps);
 return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define OFF N
#define ASZ (3*N+10)
static int a[N], C[N], bestA[N], atemp[N], Ctemp[N];
static int aext[ASZ], atempext[ASZ];
static long long bestE;
static clock_t tstart; static double timelimit;
static long long energy(int*arr){long long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=arr[i]*arr[i+k];E+=(long long)c*c;}return E;}
static void build_ext(int*arr,int*ext){for(int i=0;i<ASZ;i++)ext[i]=0;for(int i=0;i<N;i++)ext[OFF+i]=arr[i];}
static void compute_C(void){for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}}
static long long delta_single(int*CC,int*ext,int j){
  long long dE=0; int aj=ext[OFF+j];
  for(int k=1;k<N;k++){
    int t=ext[OFF+j+k]+ext[OFF+j-k];
    int dc=-2*aj*t;
    dE += 2LL*CC[k]*dc + (long long)dc*dc;
  }
  return dE;
}
static void save_best(void){FILE*f=fopen("/work/best.txt","w");if(!f)return;for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);fputc('\n',f);fclose(f);FILE*g=fopen("/work/bestE.txt","w");if(g){fprintf(g,"%lld\n",bestE);fclose(g);}}
static int read_best(void){FILE*f=fopen("/work/best.txt","r");if(!f)return 0;int n=0,ch;while((ch=fgetc(f))!=EOF&&n<N){if(ch=='+')bestA[n++]=1;else if(ch=='-')bestA[n++]=-1;}fclose(f);return n==N;}
int main(int argc,char**argv){
  timelimit=argc>1?atof(argv[1]):3.0;
  tstart=clock();
  if(!read_best()) return 1;
  bestE=energy(bestA); memcpy(a,bestA,sizeof(a)); compute_C(); long long E=bestE;
  long long iters=0;
  while((double)(clock()-tstart)/CLOCKS_PER_SEC<timelimit){
    // 1-flip descent
    int improved1=1;
    while(improved1){
      improved1=0; build_ext(a,aext);
      long long bd=0; int bj=-1;
      for(int j=0;j<N;j++){ long long d=delta_single(C,aext,j); if(d<bd){bd=d;bj=j;} }
      if(bj>=0){ a[bj]=-a[bj]; E+=bd; compute_C(); improved1=1; }
    }
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
    // best 2-flip
    long long bestd=0; int bi=-1,bj=-1;
    build_ext(a,aext);
    for(int i=0;i<N;i++){
      int dCi[N];
      int ai=a[i];
      long long dEi=0;
      for(int k=1;k<N;k++){
        int t=aext[OFF+i+k]+aext[OFF+i-k];
        int dc=-2*ai*t; dCi[k]=dc;
        dEi += 2LL*C[k]*dc + (long long)dc*dc;
      }
      if(dEi>=bestd) { /* could still combine with negative dEj; can't skip entirely */ }
      for(int k=1;k<N;k++) Ctemp[k]=C[k]+dCi[k];
      memcpy(atemp,a,sizeof(a)); atemp[i]=-a[i]; build_ext(atemp,atempext);
      for(int j=i+1;j<N;j++){
        long long dEj=delta_single(Ctemp,atempext,j);
        long long tot=dEi+dEj;
        if(tot<bestd){bestd=tot;bi=i;bj=j;}
      }
    }
    iters++;
    if(bi<0) break;
    a[bi]=-a[bi]; a[bj]=-a[bj]; E+=bestd; compute_C();
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));save_best();}
  }
  printf("FINAL E=%lld F=%.4f time=%.2f iters=%lld\n",bestE,31684.0/(2.0*bestE),(double)(clock()-tstart)/CLOCKS_PER_SEC,iters);
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <stdint.h>
#ifndef NN
#define NN 178
#endif
#define N NN
#define W (3*N)
static int Ap[W]; static int C[N]; static long long E; static int D[N]; static int tabu[N];
#define a(i) Ap[N+(i)]
static uint64_t st;
static inline uint32_t rnd(void){ st^=st<<13; st^=st>>7; st^=st<<17; return (uint32_t)(st>>32); }
static inline double drnd(void){ return (rnd()>>8)*(1.0/16777216.0); }
static void computeC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a(i)*a(i+k); C[k]=c; }
  long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; E=e;
}
static void computeD(void){
  for(int j=0;j<N;j++){
    int t=0,q=0;
    for(int k=1;k<N;k++){ int u=Ap[N+j-k]+Ap[N+j+k]; t+=C[k]*u; q+=u*u; }
    D[j]= -4*a(j)*t + 4*q;
  }
}
static inline int deltaJ(int j){
  int t=0,q=0;
  for(int k=1;k<N;k++){ int u=Ap[N+j-k]+Ap[N+j+k]; t+=C[k]*u; q+=u*u; }
  return -4*a(j)*t + 4*q;
}
static inline void doflip(int j,int d){
  int s=-2*a(j);
  for(int k=1;k<N;k++) C[k]+= s*(Ap[N+j-k]+Ap[N+j+k]);
  E+=d; a(j)=-a(j);
}
static long long bestE; static int bestseq[N]; static long long iters;
static const char* PATH;
static void rec(long long e){
  if(e<bestE){ bestE=e; memcpy(bestseq,Ap+N,sizeof(bestseq));
    FILE*f=fopen(PATH,"w"); for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"  E=%lld score=%lld iter=%lld\n",e,15842000000LL/e,iters);
  }
}
static clock_t t0;
static inline double el(void){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  double tlimit=argc>2?atof(argv[2]):10.0;
  int mode=argc>3?atoi(argv[3]):0;
  double p1=argc>4?atof(argv[4]):10;
  double p2=argc>5?atof(argv[5]):100000;
  PATH=argc>6?argv[6]:"/work/best.txt";
  const char* startf=argc>7?argv[7]:"";
  st=seed*2654435761u+12345; if(!st)st=88172645463325252ull;
  t0=clock(); bestE=1LL<<60; iters=0;
  int seedseq[N]; int haveseed=0;
  if(startf[0]){ FILE*f=fopen(startf,"r"); if(f){ int n=0,ch; while((ch=fgetc(f))!=EOF&&n<N){ if(ch=='+') seedseq[n++]=1; else if(ch=='-') seedseq[n++]=-1; } fclose(f); if(n==N) haveseed=1; } }
  int first=1; int restartcnt=0;
  while(1){
    for(int i=0;i<W;i++) Ap[i]=0;
    if(first && haveseed){ for(int i=0;i<N;i++) a(i)=seedseq[i]; }
    else if(first || bestE>=(1LL<<60)){ for(int i=0;i<N;i++) a(i)=(rnd()&1)?1:-1; }
    else { for(int i=0;i<N;i++) a(i)=bestseq[i]; }
    first=0;
    computeC();
    if(restartcnt>0){ int nf=1+(int)(rnd()%12); for(int t=0;t<nf;t++){ int p=(int)(rnd()%N); int s2=-2*a(p); for(int k=1;k<N;k++) C[k]+= s2*(Ap[N+p-k]+Ap[N+p+k]); a(p)=-a(p);} computeC(); }
    restartcnt++; fprintf(stderr,"start E=%lld\n",E);
    if(mode==0){
      computeD(); memset(tabu,0,sizeof(tabu));
      long long iter=0; double T=p1; (void)T;
      while(1){
        if((iter&63)==0 && el()>tlimit) goto done;
        int bj=-1,bd=1<<30;
        for(int j=0;j<N;j++){ if(tabu[j]<=iter && D[j]<bd){bd=D[j];bj=j;} }
        if(bj<0){ bd=1<<30; for(int j=0;j<N;j++) if(D[j]<bd){bd=D[j];bj=j;} }
        int s=-2*a(bj);
        for(int k=1;k<N;k++) C[k]+= s*(Ap[N+bj-k]+Ap[N+bj+k]);
        E+=D[bj]; a(bj)=-a(bj);
        int ten=(int)p1/2+(int)(rnd()%(int)p1)+1; tabu[bj]=(int)(iter+ten);
        computeD(); iter++; iters++;
        if(E<bestE) rec(E);
        if(iter>=(long long)p2){ /* perturb from best and continue */
          for(int i=0;i<N;i++) a(i)=bestseq[i];
          computeC();
          int nf=2+(int)(rnd()%8); for(int t=0;t<nf;t++){ int p=(int)(rnd()%N); doflip(p,deltaJ(p)); }
          computeD(); memset(tabu,0,sizeof(tabu)); iter=0;
        }
      }
    } else {
      double T0=p1, Tmin=0.08, cool=pow(Tmin/T0,1.0/p2); double T=T0;
      long long iter=0;
      while(1){
        if((iter&63)==0 && el()>tlimit) goto done;
        int j=(int)(rnd()%N); int d=deltaJ(j);
        if(d<=0 || drnd()<exp(-(double)d/T)){ doflip(j,d); }
        T*=cool; iter++; iters++;
        if(E<bestE) rec(E);
        if(T<Tmin) break;
      }
    }
  }
done:
  rec(bestE);
  fprintf(stderr,"done E=%lld score=%lld iters=%lld\n",bestE,15842000000LL/bestE,iters);
  return 0;
}

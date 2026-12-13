#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 650
static int A[N][N];
static int Ad[N];
static int x[N], h[N];
static inline double rnd(){ return (rand()+0.5)/2147483648.0; }
static long long energy(int *xx){
  long long e=0; for(int i=0;i<N;i++){ long long s=0; for(int k=0;k<N;k++) s+= (long long)A[i][k]*xx[k]; e += s*xx[i]; }
  return e;
}
int main(int argc,char**argv){
  FILE*f=fopen("Amat.npy","rb"); // skip numpy header
  char magic[6]; fread(magic,1,6,f); unsigned short hl; fread(&hl,2,1,f); fseek(f,hl,SEEK_CUR);
  int32_t *buf=malloc(sizeof(int32_t)*N*N); fread(buf,4,N*N,f); fclose(f);
  for(int i=0;i<N;i++){Ad[i]=buf[i*N+i]; for(int k=0;k<N;k++) A[i][k]=buf[i*N+k];}
  srand(atoi(argv[1]));
  double T0=atof(argv[2]), T1=atof(argv[3]);
  long long steps=atoll(argv[4]);
  // init
  for(int i=0;i<N;i++) x[i]= (rand()&1)?1:-1;
  for(int i=0;i<N;i++){ long long s=0; for(int k=0;k<N;k++) if(k!=i) s+=A[i][k]*x[k]; h[i]=(int)s; }
  long long E=energy(x);
  long long bestE=E; int best[N]; memcpy(best,x,sizeof(x));
  long long per = steps;
  for(long long s=0;s<per;s++){
    double frac=(double)s/per;
    double T=T0*pow(T1/T0,frac);
    int i=rand()%N;
    int delta=-4*x[i]*h[i];
    int acc;
    if(delta<=0) acc=1; else { double u=rnd(); acc = (u < exp(-(double)delta/T)); }
    if(acc){
      int xi=x[i]; E+=delta;
      for(int k=0;k<N;k++) h[k]-=2*xi*A[k][i];
      h[i]+=2*xi*Ad[i];
      x[i]=-xi;
      if(E<bestE){bestE=E; memcpy(best,x,sizeof(x));
        FILE*g=fopen("best_sa.txt","w"); for(int j=0;j<N;j++) fputc(x[j]>0?'+':'-',g); fputc('\n',g); fclose(g);
      }
    }
  }
  printf("final E=%lld best=%lld\n",E,bestE);
  return 0;
}

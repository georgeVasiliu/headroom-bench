#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define OFF N
static int ap[3*N+8]; static int C[N+2]; static long E;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int ri(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double r01(){ return (xr()>>11)*(1.0/9007199254740992.0);}
#define A(i) ap[(i)+OFF]
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=A(i)*A(i+k); C[k]=c; E+=(long)c*c; } }
static inline int deltaFlip(int j){ int s=0; int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); int dk=-2*aj*d; s+= 2*C[k]*dk + dk*dk; } return s; }
static inline void doFlip(int j,int dE){ int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); C[k]+= -2*aj*d; } A(j)=-aj; E+=dE; }
static long bestE=1L<<60; static int best[N+1];
static void noteBest(){ if(E<bestE){bestE=E; for(int i=1;i<=N;i++) best[i]=A(i);} }
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=12345;
  FILE*fp=fopen(argv[3],"r"); int ch,i=1; while((ch=fgetc(fp))!=EOF&&i<=N){ if(ch=='+'){A(i)=1;i++;} else if(ch=='-'){A(i)=-1;i++;} } fclose(fp);
  int seed[N+1]; for(i=1;i<=N;i++) seed[i]=A(i);
  clock_t t0=clock(); computeC(); noteBest();
  long att=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>=tl)break;
    double frac=el/tl;
    double T=250.0*pow(0.3/250.0,frac);
    memset(ap,0,sizeof(ap)); for(i=1;i<=N;i++) A(i)=best[i];
    computeC();
    for(int it=0;it<20000;it++){
      int two = (ri(100)<15);
      if(!two){
        int j=1+ri(N); int d=deltaFlip(j); att++;
        if(d<=0||r01()<exp(-(double)d/T)) doFlip(j,d);
      } else {
        int p=1+ri(N), q=1+ri(N); if(p==q) q=q%N+1;
        int d1=deltaFlip(p); doFlip(p,d1);
        int d2=deltaFlip(q); doFlip(q,d2);
        long dE=(long)d1+d2; att++;
        if(!(dE<=0||r01()<exp(-(double)dE/T))){ doFlip(q,-d2); doFlip(p,-d1); }
      }
      noteBest();
    }
  }
  printf("bestE %ld att %ld time %.2f\n",bestE,att,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*g=fopen("fin.txt","w"); for(i=1;i<=N;i++) fputc(best[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  return 0;
}

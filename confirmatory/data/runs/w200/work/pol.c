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
#define A(i) ap[(i)+OFF]
static void computeC(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=A(i)*A(i+k); C[k]=c; E+=(long)c*c; } }
static inline int deltaFlip(int j){ int s=0; int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); int dk=-2*aj*d; s+= 2*C[k]*dk + dk*dk; } return s; }
static inline void doFlip(int j,int dE){ int aj=A(j);
  for(int k=1;k<N;k++){ int d=A(j-k)+A(j+k); C[k]+= -2*aj*d; } A(j)=-aj; E+=dE; }
static long bestE=1L<<60; static int best[N+1];
static void noteBest(){ if(E<bestE){bestE=E; for(int i=1;i<=N;i++) best[i]=A(i);} }
static int dEa[N+2]; static long tabuUntil[N+2];
static long tabu(long iters,int ten,clock_t t0,double tl){
  long be=E; for(int i=1;i<=N;i++) tabuUntil[i]=0; long it=0;
  while(it<iters){ if((it&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl) return be; }
    int bd=1<<30,bj=-1;
    for(int j=1;j<=N;j++){ int d=deltaFlip(j); dEa[j]=d;
      if(it>=tabuUntil[j]||E+d<be){ if(d<bd){bd=d;bj=j;} } }
    if(bj<0){ for(int j=1;j<=N;j++) if(dEa[j]<bd){bd=dEa[j];bj=j;} }
    doFlip(bj,bd); it++; tabuUntil[bj]=it+ten/2+ri(ten/2+1);
    if(E<be){be=E; noteBest();} }
  return be;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  rs=argc>2?strtoull(argv[2],0,10):88172645463325252ULL; if(!rs)rs=12345;
  FILE*fp=fopen(argv[3],"r"); int ch,i=1; while((ch=fgetc(fp))!=EOF&&i<=N){ if(ch=='+'){A(i)=1;i++;} else if(ch=='-'){A(i)=-1;i++;} } fclose(fp);
  clock_t t0=clock();
  computeC(); noteBest();
  int cur[N+1]; memcpy(cur,best,sizeof(cur)); long curE=bestE;
  long runs=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=tl)break;
    memset(ap,0,sizeof(ap)); for(int j=1;j<=N;j++) A(j)=cur[j];
    int np=1+ri(6); for(int t=0;t<np;t++) A(1+ri(N))*=-1;
    computeC(); noteBest();
    long be=tabu(4000,14,t0,tl); runs++;
    if(be<curE){ curE=be; memcpy(cur,best,sizeof(cur)); }
  }
  printf("bestE %ld runs %ld time %.2f\n",bestE,runs,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*g=fopen("pol.txt","w"); for(i=1;i<=N;i++) fputc(best[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  return 0;
}

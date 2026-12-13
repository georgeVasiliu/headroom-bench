#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N]; static int bb[4*N+4];
#define B (bb+2*N)
static int C[N]; static int E;
static int besta[N]; static int bestE;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double elapsed(clock_t t0){ return (double)(clock()-t0)/CLOCKS_PER_SEC; }
static void compute_all(void){ for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++)s+=a[i]*a[i+k];C[k]=s;} E=0; for(int k=1;k<N;k++)E+=C[k]*C[k]; }
static inline int deltaE(int i){ int ai=B[i];int dE=0; for(int k=1;k<N;k++){int v=B[i+k]+B[i-k]; dE+=v*v-ai*C[k]*v;} return 4*dE; }
static inline void apply(int i,int d){ int ai=B[i]; for(int k=1;k<N;k++){int v=B[i+k]+B[i-k]; C[k]-=2*ai*v;} B[i]=-ai;a[i]=-ai;E+=d; }
static void savebest(void){ FILE*f=fopen("best.txt","w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static void syncb(void){ memset(bb,0,sizeof(bb)); for(int i=0;i<N;i++) B[i]=a[i]; }
static int descend1(void){ int ch=0; for(;;){ int bi=-1,bd=0; for(int i=0;i<N;i++){int d=deltaE(i); if(bi<0||d<bd){bd=d;bi=i;}} if(bd>=0) break; apply(bi,bd); ch++; } return ch; }
/* best 2-flip move using Gram trick */
static int D[N][N];
static int best2(void){
  for(int i=0;i<N;i++){ int ai=B[i]; for(int k=1;k<N;k++){ int v=B[i+k]+B[i-k]; D[i][k]=-2*ai*v; } }
  int d1[N]; for(int i=0;i<N;i++){ long long s=0; for(int k=1;k<N;k++) s+=2LL*C[k]*D[i][k]+D[i][k]*D[i][k]; d1[i]=(int)s; }
  int bi=-1,bj=-1; long long bd=0;
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
    long long cr=0; for(int k=1;k<N;k++) cr+=(long long)D[i][k]*D[j][k];
    long long d=d1[i]+d1[j]+2*cr;
    if(d<bd){bd=d;bi=i;bj=j;}
  }
  if(bi<0) return 0;
  int d=deltaE(bi); apply(bi,d); d=deltaE(bj); apply(bj,d);
  return 1;
}
int main(int argc,char**argv){
  double tl=argc>1?atof(argv[1]):10.0;
  rs=argc>2?atoll(argv[2]):1; rs=rs*2654435761ULL+88172645463325252ULL; for(int i=0;i<64;i++) rnd();
  FILE*f=fopen("best.txt","r"); char buf[512]; fscanf(f,"%511s",buf); fclose(f);
  for(int i=0;i<N;i++) a[i]=buf[i]=='+'?1:-1;
  syncb(); compute_all(); bestE=E; memcpy(besta,a,sizeof(a));
  fprintf(stderr,"start E %d\n",E);
  clock_t t0=clock();
  while(elapsed(t0)<tl){
    int c1=descend1();
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();fprintf(stderr,"desc1 E %d sc %lld\n",E,15842000000LL/E);}
    if(!best2()) { /* try random 3-flip kicks */
      int imp=0;
      for(int t=0;t<200000 && elapsed(t0)<tl;t++){
        int i=rnd()%N,j=rnd()%N,l=rnd()%N; if(i==j||j==l||i==l) continue;
        int Esv=E; int d;
        d=deltaE(i); apply(i,d); d=deltaE(j); apply(j,d); d=deltaE(l); apply(l,d);
        if(E<bestE){ imp=1; bestE=E; memcpy(besta,a,sizeof(a)); savebest(); fprintf(stderr,"tri E %d sc %lld\n",E,15842000000LL/E); break; }
        /* undo */
        d=deltaE(l); apply(l,d); d=deltaE(j); apply(j,d); d=deltaE(i); apply(i,d); E=Esv;
      }
      if(!imp){ /* random kick */
        for(int t=0;t<8;t++){int p=rnd()%N; int d=deltaE(p); apply(p,d);}
        continue;
      }
    }
    if(E<bestE){bestE=E;memcpy(besta,a,sizeof(a));savebest();fprintf(stderr,"b2 E %d sc %lld\n",E,15842000000LL/E);}
  }
  printf("polish best E %d score %lld\n",bestE,15842000000LL/bestE);
}

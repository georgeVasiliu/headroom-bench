#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N+1],C[N]; static long long E; static long long dE[N+1];
static unsigned long long rs=99991ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int m){return (int)(rnd()%(unsigned long long)m);}
static double now(void){return (double)clock()/CLOCKS_PER_SEC;}
static void computeC(void){E=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}}
static inline long long dSingle(int i){
  int ai=a[i]; long long de=0; int kmax=(i-1>N-i)?i-1:N-i;
  for(int k=1;k<=kmax;k++){int s=0;if(i+k<=N)s+=a[i+k];if(k<i)s+=a[i-k];int d=-2*ai*s;int nv=C[k]+d;de+=(long long)nv*nv-(long long)C[k]*C[k];}
  return de;
}
static inline void flip(int i){
  int ai=a[i]; int kmax=(i-1>N-i)?i-1:N-i;
  for(int k=1;k<=kmax;k++){int s=0;if(i+k<=N)s+=a[i+k];if(k<i)s+=a[i-k];C[k]+=-2*ai*s;}
  a[i]=-ai;
}
static void saveBest(const char*p){FILE*f=fopen(p,"w");for(int i=1;i<=N;i++)fputc(a[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static long long bestE; static int bestA[N+1];
static void rec(const char*p){ if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(int)*(N+1));saveBest(p);fprintf(stderr,"E=%lld\n",E);} }
int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):2.0;
  const char*out=argc>2?argv[2]:"mout.txt";
  rs=argc>3?(unsigned long long)atoll(argv[3])*2654435761ULL+7:7;
  FILE*f=fopen(argv[4]?argv[4]:"rA.txt","r"); int n=0,ch;
  while((ch=fgetc(f))!=EOF){if(ch=='+'&&n<N)a[++n]=1;else if(ch=='-'&&n<N)a[++n]=-1;} fclose(f);
  for(int i=n+1;i<=N;i++)a[i]=(rnd()&1)?1:-1;
  computeC(); bestE=E; memcpy(bestA,a,sizeof(int)*(N+1)); saveBest(out);
  fprintf(stderr,"start E=%lld\n",E);
  double t0=now(); int fails=0;
  while(now()-t0<budget){
    /* 1-flip steepest descent */
    int improved=1;
    while(improved && now()-t0<budget){
      improved=0; long long bv=0; int bi=-1;
      for(int i=1;i<=N;i++){long long d=dSingle(i); if(d<bv){bv=d;bi=i;}}
      if(bi>0){flip(bi);E+=bv;improved=1;rec(out);}
    }
    if(now()-t0>=budget) break;
    /* 2-flip escape */
    long long bv=0; int bi=0,bj=0;
    for(int i=1;i<=N;i++){
      long long di=dSingle(i); flip(i); E+=di;
      for(int j=i+1;j<=N;j++){ long long dj=dSingle(j); long long tot=di+dj; if(tot<bv){bv=tot;bi=i;bj=j;} }
      flip(i); E-=di;
      if(now()-t0>=budget) break;
    }
    if(bi>0){ long long d1=dSingle(bi); flip(bi); E+=d1; long long d2=dSingle(bj); flip(bj); E+=d2;
      computeC(); rec(out); continue; }
    if(now()-t0>=budget) break;
    /* 3-flip escape */
    bv=0; int ci=0,cj=0,ck=0;
    for(int i=1;i<=N && now()-t0<budget;i++){
      long long di=dSingle(i); flip(i); E+=di;
      for(int j=i+1;j<=N;j++){
        long long dj=dSingle(j); flip(j); E+=dj;
        for(int k=j+1;k<=N;k++){ long long dk=dSingle(k); long long tot=di+dj+dk; if(tot<bv){bv=tot;ci=i;cj=j;ck=k;} }
        flip(j); E-=dj;
      }
      flip(i); E-=di;
    }
    if(ci>0){ long long d1=dSingle(ci);flip(ci);E+=d1; long long d2=dSingle(cj);flip(cj);E+=d2; long long d3=dSingle(ck);flip(ck);E+=d3; computeC(); rec(out); continue; }
    if(now()-t0>=budget) break;
    /* random perturbation of 3 bits then continue */
    fails++;
    if(fails>60) break;
    for(int t=0;t<3;t++){int i=1+rndint(N); flip(i);}
    computeC();
  }
  memcpy(a,bestA,sizeof(int)*(N+1)); saveBest(out);
  fprintf(stderr,"done bestE=%lld\n",bestE); printf("bestE %lld\n",bestE); return 0;
}

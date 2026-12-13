#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 200
static int n = 178;
static signed char a[MAXN];
static int C[MAXN];
static long E;
static unsigned long long st = 88172645463325252ULL;
static inline unsigned long long rnd64(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }

static inline long dE(int j){
  long d=0; int aj=a[j];
  int cj=-4*aj;
  for(int k=1;k<n;k++){
    int u=0,i=j+k; if(i<n) u+=a[i];
    i=j-k; if(i>=0) u+=a[i];
    if(u) d += (long)u*(4*u + cj*C[k]);
  }
  return d;
}
static inline void apply(int j){
  int aj=a[j]; a[j]=-aj;
  for(int k=1;k<n;k++){
    int s=0,i=j+k; if(i<n) s+=aj*a[i];
    i=j-k; if(i>=0) s+=a[i]*aj;
    if(s){ int dc=-2*s; C[k]+=dc; E += 2*(long)C[k]*dc - (long)dc*dc; }
  }
}
static void computeE(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long)c*c; }
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static long bestE; static signed char besta[MAXN];
static long sweeps=0;
static void descend(void){
  for(;;){
    long bd=0; int bj=-1;
    sweeps++;
    for(int j=0;j<n;j++){ long d=dE(j); if(d<bd){ bd=d; bj=j; } }
    if(bj<0) break;
    apply(bj);
  }
}
static long loadf(const char*fn){
  FILE*fi=fopen(fn,"r"); if(!fi) return -1;
  int i=0,ch; while((ch=fgetc(fi))!=EOF && i<n){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; }
  fclose(fi); return i;
}
int main(int argc,char**argv){
  const char*mode=argc>1?argv[1]:"desc";
  if(argc>3) st=(unsigned long long)strtoull(argv[3],0,10)*2654435761ULL+12345ULL;
  if(!st) st=1;
  if(argc>2 && argv[2][0]!='-') loadf(argv[2]);
  else for(int i=0;i<n;i++) a[i]=(rnd64()&1)?1:-1;
  computeE();
  bestE=E; memcpy(besta,a,MAXN);
  if(!strcmp(mode,"desc")){
    clock_t t0=clock();
    descend();
    fprintf(stderr,"desc E0->E=%ld score=%ld sweeps=%ld time=%.3f\n", E, 15842000000L/E, sweeps,(double)(clock()-t0)/CLOCKS_PER_SEC);
    save("/work/d1.txt");
  } else if(!strcmp(mode,"stats")){
    int T=atoi(argv[4]);
    long sum=0,mn=1L<<60,mx=0; clock_t t0=clock();
    for(int t=0;t<T;t++){
      for(int i=0;i<n;i++) a[i]=(rnd64()&1)?1:-1;
      computeE(); descend();
      sum+=E; if(E<mn)mn=E; if(E>mx)mx=E;
      if(E<bestE){bestE=E;memcpy(besta,a,MAXN);save("/work/d1.txt");}
    }
    double tm=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"stats T=%d mean=%.1f min=%ld max=%ld sweeps=%ld sweeps/s=%.0f time=%.2f\n",T,(double)sum/T,mn,mx,sweeps,sweeps/tm,tm);
  } else if(!strcmp(mode,"ils")){
    double tlim=atof(argv[4]); int kmax=argc>5?atoi(argv[5]):6;
    descend();
    if(E<bestE){bestE=E;memcpy(besta,a,MAXN);save("/work/d1.txt");}
    long curE=E; signed char cura[MAXN]; memcpy(cura,a,MAXN);
    clock_t t0=clock(); long it=0, stall=0; int k=2;
    while(1){
      if((it&63)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
      it++;
      memcpy(a,cura,MAXN); computeE();
      for(int t=0;t<k;t++) apply((int)(rnd64()%n));
      descend();
      if(E<bestE){ bestE=E; memcpy(besta,a,MAXN); save("/work/d1.txt"); stall=0; }
      else stall++;
      if(E<=curE){ curE=E; memcpy(cura,a,MAXN); k = (k<kmax)? k+1 : 2; }
      else { if(stall>200){ memcpy(cura,besta,MAXN); curE=bestE; stall=0; k=2; } }
      if((it%5000)==0){ for(int i=0;i<n;i++) a[i]=(rnd64()&1)?1:-1; computeE(); descend();
        if(E<curE){curE=E;memcpy(cura,a,MAXN);} }
    }
    fprintf(stderr,"ils bestE=%ld score=%ld iters=%ld sweeps=%ld time=%.1f\n", bestE, 15842000000L/bestE, it, sweeps, (double)(clock()-t0)/CLOCKS_PER_SEC);
  }
  return 0;
}

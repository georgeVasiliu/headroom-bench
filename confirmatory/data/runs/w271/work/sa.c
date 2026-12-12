#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int n = 178;
static signed char a[200];
static int C[200];
static long E;
static unsigned long long st = 88172645463325252ULL;
static inline unsigned long long rnd64(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline double urand(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static inline long dE(int j){
  long d=0; int aj=a[j];
  for(int k=1;k<n;k++){
    int s=0,i=j+k; if(i<n) s+=aj*a[i];
    i=j-k; if(i>=0) s+=a[i]*aj;
    if(s){ int dc=-2*s; d += 2*(long)C[k]*dc + (long)dc*dc; }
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
int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10.0;
  if(argc>2) st = (unsigned long long)strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  if(st==0) st=1;
  const char*out = argc>3?argv[3]:"/work/best.txt";
  FILE*fi = argc>4?fopen(argv[4],"r"):NULL;
  if(fi){ int i=0,ch; while((ch=fgetc(fi))!=EOF && i<n){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; } fclose(fi); }
  else for(int i=0;i<n;i++) a[i]= (rnd64()&1)?1:-1;
  computeE();
  long bestE=E; signed char besta[200]; memcpy(besta,a,200);
  save(out);
  clock_t t0=clock();
  double T=8.0, alpha;
  long iter=0;
  int round=0;
  double Tmin=0.35;
  long itersPerRound = 300L*n;
  alpha = pow(Tmin/T, 1.0/(double)itersPerRound);
  while(1){
    if((iter & 1023)==0){
      double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlim) break;
    }
    int j=(int)(rnd64()%n);
    long d=dE(j);
    if(d<=0 || urand() < exp(-(double)d/T)) apply(j);
    iter++;
    if(E<bestE){ bestE=E; memcpy(besta,a,200); save(out); }
    if((iter % itersPerRound)==0){
      // restart from best, fresh temperature
      round++;
      memcpy(a,besta,200); computeE();
      T = 8.0;
      if(round%3==0){ for(int i=0;i<n;i++) a[i]=(rnd64()&1)?1:-1; computeE(); }
      if(round%3==1){ // perturb best by a few random flips
        int m = 4 + (int)(rnd64()%8);
        for(int t=0;t<m;t++){ int jj=(int)(rnd64()%n); apply(jj);} }
      alpha = pow(Tmin/T, 1.0/(double)itersPerRound);
    }
    T*=alpha;
    if(T<Tmin) T=Tmin;
  }
  memcpy(a,besta,200); computeE();
  fprintf(stderr,"bestE=%ld score=%ld iters=%ld\n", bestE, 15842000000L/bestE, iter);
  printf("%ld\n", bestE);
  return 0;
}

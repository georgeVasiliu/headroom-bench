#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define OFF 256
#define MAXN 200
static int n = 178;
static signed char ap[OFF+MAXN+OFF];
#define A(i) ap[(OFF)+(i)]
static int C[MAXN];
static long E;
static unsigned long long st = 88172645463325252ULL;
static inline unsigned long long rnd64(void){ st^=st<<13; st^=st>>7; st^=st<<17; return st; }
static inline int ctz(unsigned x){ return __builtin_ctz(x); }

static inline void apply(int j){
  int J=OFF+j;
  int aj=ap[J]; ap[J]=-aj;
  for(int k=1;k<n;k++){
    int s = aj*(ap[J+k]+ap[J-k]);
    E += 4*(long)s*((long)s - C[k]);
    C[k] -= 2*s;
  }
}
static void computeE(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=A(i)*A(i+k); C[k]=c; E+=(long)c*c; }
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++) fputc(A(i)>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static long bestE; static signed char besta[MAXN];
static long dE(int j){
  long d=0; int J=OFF+j; int aj=ap[J];
  for(int k=1;k<n;k++){
    int u=ap[J+k]+ap[J-k];
    if(u) d += (long)u*(4*u - 4*aj*C[k]);
  }
  return d;
}
static void descend(void){
  for(;;){
    long bd=0; int bj=-1;
    for(int j=0;j<n;j++){ long d=dE(j); if(d<bd){ bd=d; bj=j; } }
    if(bj<0) break;
    apply(bj);
  }
}
int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10.0;
  int W = argc>2?atoi(argv[2]):16;
  if(argc>3) st=(unsigned long long)strtoull(argv[3],0,10)*2654435761ULL+12345ULL;
  if(!st) st=1;
  const char*out = argc>4?argv[4]:"/work/lns.txt";
  FILE*fi = argc>5?fopen(argv[5],"r"):NULL;
  memset(ap,0,sizeof(ap));
  if(fi){ int i=0,ch; while((ch=fgetc(fi))!=EOF && i<n){ if(ch=='+')A(i++)=1; else if(ch=='-')A(i++)=-1; } fclose(fi); }
  else for(int i=0;i<n;i++) A(i)=(rnd64()&1)?1:-1;
  computeE();
  bestE=E; for(int i=0;i<n;i++) besta[i]=A(i);
  save(out);
  descend();
  if(E<bestE){bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); save(out);}
  clock_t t0=clock();
  unsigned lim = 1u<<W;
  long wins=0;
  while(1){
    if((wins&15)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    wins++;
    int start = (int)(((rnd64()>>16)*(unsigned long long)(n-W+1))>>48);
    if(start<0) start=0; if(start>n-W) start=n-W;
    long bl=E; unsigned bmask=0; unsigned cur=0;
    for(unsigned i=1;i<lim;i++){
      int b=ctz(i);
      apply(start+b);
      if(E<bl){ bl=E; bmask = i^(i>>1); }
    }
    cur = (lim-1)^((lim-1)>>1);
    for(int b=0;b<W;b++) if(cur>>b &1) apply(start+b);
    for(int b=0;b<W;b++) if(bmask>>b &1) apply(start+b);
    computeE();
    descend();
    if(E<bestE){ bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); save(out); }
    if((wins%20)==0){ /* diversification: random kick from best occasionally */
      if((rnd64()&3)==0){
        for(int i=0;i<n;i++) A(i)=besta[i];
        computeE();
        int m=6+(int)(rnd64()%14);
        for(int t=0;t<m;t++) apply((int)(rnd64()%n));
        descend();
        if(E<bestE){ bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); save(out); }
      }
    }
  }
  fprintf(stderr,"LNS W=%d bestE=%ld score=%ld windows=%ld time=%.1f\n", W, bestE, 15842000000L/bestE, wins, (double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}

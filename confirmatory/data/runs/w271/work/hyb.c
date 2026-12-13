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
static inline void apply(int j){
  int J=OFF+j; int aj=ap[J]; ap[J]=-aj;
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
/* returns delta E for flip j */
static inline long dEj(int j){
  int J=OFF+j; int aj=ap[J];
  long S1=0,S2=0;
  for(int k=1;k<n;k++){ int u=ap[J+k]+ap[J-k]; S1+=(long)u*u; S2+=(long)C[k]*u; }
  return 4*S1-4*(long)aj*S2;
}
static void descend(void){
  for(;;){
    long bd=0; int bj=-1;
    for(int j=0;j<n;j++){ long d=dEj(j); if(d<bd){ bd=d; bj=j; } }
    if(bj<0) break;
    apply(bj);
  }
}
static void lns(double tlim,int W){
  clock_t t0=clock(); unsigned lim=1u<<W; long wins=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    wins++;
    int start=(int)(((rnd64()>>16)*(unsigned long long)(n-W+1))>>48);
    if(start<0)start=0; if(start>n-W)start=n-W;
    long bl=E; unsigned bmask=0;
    for(unsigned i=1;i<lim;i++){ apply(start+__builtin_ctz(i)); if(E<bl){bl=E;bmask=i^(i>>1);} }
    unsigned cur=(lim-1)^((lim-1)>>1);
    for(int b=0;b<W;b++) if(cur>>b&1) apply(start+b);
    for(int b=0;b<W;b++) if(bmask>>b&1) apply(start+b);
    computeE(); descend();
    if(E<bestE){bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); }
  }
  fprintf(stderr,"  [lns] wins=%ld best=%ld\n",wins,bestE);
}
int main(int argc,char**argv){
  double t1 = argc>1?atof(argv[1]):10.0;
  double t2 = argc>2?atof(argv[2]):0.0;
  if(argc>3) st=(unsigned long long)strtoull(argv[3],0,10)*2654435761ULL+12345ULL;
  if(!st) st=1;
  const char*out = argc>4?argv[4]:"/work/h.txt";
  FILE*fi = (argc>5 && argv[5][0]!='-')?fopen(argv[5],"r"):NULL;
  memset(ap,0,sizeof(ap));
  if(fi){ int i=0,ch; while((ch=fgetc(fi))!=EOF && i<n){ if(ch=='+')A(i++)=1; else if(ch=='-')A(i++)=-1; } fclose(fi); }
  else for(int i=0;i<n;i++) A(i)=(rnd64()&1)?1:-1;
  computeE();
  bestE=E; for(int i=0;i<n;i++) besta[i]=A(i);
  save(out);
  descend();
  if(E<bestE){bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); save(out);}
  fprintf(stderr,"init after descend E=%ld\n",E);
  int tabu[MAXN]; for(int i=0;i<n;i++) tabu[i]=0;
  clock_t t0=clock(), tp=t0;
  long iter=0, sinceImp=0, maxStall = 200000;
  long tenureBase = 6 + n/12;
  int W=16;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>t1) break;
    if((double)(clock()-tp)/CLOCKS_PER_SEC>2.0){
      tp=clock();
      fprintf(stderr," t=%.1f iter=%ld best=%ld E=%ld\n",el,iter,bestE,E);
    }
    iter++;
    long bd=1L<<60; int bj=-1;
    for(int j=0;j<n;j++){
      if(tabu[j]>iter) continue;
      long d=dEj(j);
      if(d<bd || (d==bd && (rnd64()&1))){ bd=d; bj=j; }
    }
    if(bj<0){ for(int j=0;j<n;j++){ long d=dEj(j); if(d<bd||(d==bd&&(rnd64()&1))){bd=d;bj=j;} } }
    apply(bj);
    tabu[bj]=(int)(iter+tenureBase+(long)(rnd64()%(tenureBase)));
    if(E<bestE){ bestE=E; for(int i=0;i<n;i++) besta[i]=A(i); save(out); sinceImp=0; }
    else sinceImp++;
    if(sinceImp>maxStall){
      sinceImp=0;
      for(int i=0;i<n;i++) A(i)=besta[i];
      computeE();
      int m=8+(int)(rnd64()%20);
      for(int t=0;t<m;t++) apply((int)(rnd64()%n));
      descend();
      if(E<bestE){bestE=E;for(int i=0;i<n;i++)besta[i]=A(i);save(out);}
      for(int i=0;i<n;i++) tabu[i]=0;
    }
  }
  fprintf(stderr,"after tabu: best=%ld iters=%ld\n",bestE,iter);
  if(t2>0){ for(int i=0;i<n;i++) A(i)=besta[i]; computeE(); lns(t2,W); }
  for(int i=0;i<n;i++) A(i)=besta[i];
  computeE();
  fprintf(stderr,"FINAL bestE=%ld score=%ld\n",bestE,15842000000L/bestE);
  return 0;
}

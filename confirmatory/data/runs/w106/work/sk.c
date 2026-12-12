#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int n=N;
static signed char a[N]; static int C[N];
static inline uint64_t rnd(uint64_t*s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}
static inline int rn(uint64_t*s,int m){return (int)((rnd(s)>>33)%(uint32_t)m);}
/* free bits: idx 0..89 -> a[0..89]; a[i-1]=(-1)^i a[179-i] for i=90..178 (1-indexed) */
static void build(signed char*freeb){
  for(int i=0;i<90;i++) a[i]=freeb[i];
  for(int i=90;i<=178;i++){ int sign = (i&1)? -1: 1; a[i-1]= sign * a[179-i]; }
}
static void recomputeC(){ for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];C[k]=s;} }
static int energy(){int E=0;for(int k=1;k<n;k++)E+=C[k]*C[k];return E;}
static int dE(int p,int q){ /* flip positions p and q (q=-1 if single) */
  int d=0;
  for(int k=1;k<n;k++){
    int t=0;
    if(p+k<n) t+=a[p]*a[p+k];
    if(p-k>=0) t+=a[p-k]*a[p];
    if(q>=0){ if(q+k<n) t+=a[q]*a[q+k]; if(q-k>=0) t+=a[q-k]*a[q]; }
    if(q>=0 && (q-p==k)) t-=2*a[p]*a[q];
    if(q>=0 && (p-q==k)) t-=2*a[p]*a[q];
    int dk=-2*t;
    d+=2*C[k]*dk+dk*dk;
  }
  return d;
}
static void doflip(int p,int q){
  for(int k=1;k<n;k++){
    int t=0;
    if(p+k<n) t+=a[p]*a[p+k];
    if(p-k>=0) t+=a[p-k]*a[p];
    if(q>=0){ if(q+k<n) t+=a[q]*a[q+k]; if(q-k>=0) t+=a[q-k]*a[q]; }
    if(q>=0 && (q-p==k)) t-=2*a[p]*a[q];
    if(q>=0 && (p-q==k)) t-=2*a[p]*a[q];
    C[k]+=-2*t;
  }
  a[p]=-a[p]; if(q>=0) a[q]=-a[q];
}
static signed char best[N]; static int bestE=1<<30;
static const char*OUT="sk_best.txt";
static void savebest(){FILE*f=fopen(OUT,"w");for(int i=0;i<n;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  uint64_t s=argc>1?strtoull(argv[1],0,10):1; if(!s)s=1;
  double tlim=argc>2?atof(argv[2]):5.0;
  int ttlo=argc>3?atoi(argv[3]):4, tthi=argc>4?atoi(argv[4]):12;
  long runlen=argc>5?atol(argv[5]):2000;
  if(argc>6) OUT=argv[6];
  clock_t t0=clock();
  signed char fb[90]; for(int i=0;i<90;i++) fb[i]=(rnd(&s)>>40)&1?1:-1;
  build(fb); recomputeC(); int E=energy();
  /* random baseline print */
  fprintf(stderr,"random skew E=%d\n",E);
  bestE=E; memcpy(best,a,n); savebest();
  int tabu[90]; memset(tabu,0,sizeof tabu);
  long it=0;
  int D[90],P[90],Q[90];
  for(int f=0;f<90;f++){ P[f]=f; Q[f]=(f==0||f==89)?-1:178-f; }
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    long stop=it+runlen;
    while(it<stop){
      int bd=1<<30,bj=-1;
      for(int f=0;f<90;f++){ int d=dE(P[f],Q[f]); D[f]=d;
        if(tabu[f]<=it||E+d<bestE){ if(d<bd){bd=d;bj=f;} } }
      if(bj<0){bd=1<<30;for(int f=0;f<90;f++) if(D[f]<bd){bd=D[f];bj=f;}}
      doflip(P[bj],Q[bj]); E+=bd; tabu[bj]=it+ttlo+rn(&s,tthi-ttlo+1); it++;
      if(E<bestE){bestE=E;memcpy(best,a,n);savebest();fprintf(stderr,"E=%d it=%ld\n",bestE,it);}
    }
    /* perturb */
    int mode=rn(&s,3);
    if(mode==0){ build(best); for(int i=0;i<90;i++) fb[i]=a[i]; int k=1+rn(&s,8); for(int q=0;q<k;q++){int f=rn(&s,90); fb[f]=-fb[f]; } build(fb); }
    else if(mode==1){ build(best); for(int i=0;i<90;i++) fb[i]=a[i]; int k=1+rn(&s,3); for(int q=0;q<k;q++){int f=rn(&s,90); fb[f]=-fb[f];} build(fb);}
    else { for(int i=0;i<90;i++) fb[i]=(rnd(&s)>>40)&1?1:-1; build(fb); }
    recomputeC(); E=energy(); memset(tabu,0,sizeof tabu);
  }
  printf("BEST %d\n",bestE);
  return 0;
}

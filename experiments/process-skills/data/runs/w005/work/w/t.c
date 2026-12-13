#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>
#include <stdint.h>
#define N 178
#define KPAD 192
static int a[N], C[N];
static long long E;
static int16_t av[512], avr[512], Cp[256];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void rebuild(void){
  for(int i=0;i<N;i++){av[i]=a[i];avr[N-1-i]=a[i];}
  for(int i=N;i<512;i++){av[i]=0;avr[i]=0;}
  Cp[0]=0;for(int k=1;k<N;k++)Cp[k]=C[k];for(int k=N;k<256;k++)Cp[k]=0;
}
static void recompute(void){
  E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
  rebuild();
}
static inline int hsum256(__m256i v){
  __m128i lo=_mm256_castsi256_si128(v), hi=_mm256_extracti128_si256(v,1);
  __m128i s=_mm_add_epi32(lo,hi);
  s=_mm_hadd_epi32(s,s); s=_mm_hadd_epi32(s,s);
  return _mm_cvtsi128_si32(s);
}
static inline void deltas(long long *d, const int16_t*Cp){
  int F[N], G[N];
  for(int p=0;p<N;p++){
    __m256i acc=_mm256_setzero_si256();
    const int16_t*ap=av+p;
    for(int k=0;k<KPAD;k+=16){
      acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(Cp+k)),_mm256_loadu_si256((const __m256i*)(ap+k))));
    }
    F[p]=hsum256(acc);
  }
  for(int q=0;q<N;q++){
    __m256i acc=_mm256_setzero_si256();
    const int16_t*ap=avr+q;
    for(int k=0;k<KPAD;k+=16){
      acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(Cp+k)),_mm256_loadu_si256((const __m256i*)(ap+k))));
    }
    G[N-1-q]=hsum256(acc);
  }
  for(int p=0;p<N;p++){
    int K = p< N-1-p ? p : N-1-p;
    int g=0;
    if(K>0){
      __m256i acc=_mm256_setzero_si256();
      const int16_t*x=av+p+1, *y=avr+(N-p);
      int k=0;
      for(;k+16<=K;k+=16) acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(x+k)),_mm256_loadu_si256((const __m256i*)(y+k))));
      g=hsum256(acc);
      for(;k<K;k++) g+= (int)x[k]*(int)y[k];
    }
    int M=(K+g)/2;
    long long S=(long long)a[p]*(F[p]+G[p]);
    d[p]=-4*S+16*(long long)M+4*(long long)(N-1-2*K);
  }
}
static inline void doflip(int p){
  int ap=a[p];
  for(int k=1;k<N;k++){int t=0;
    if(p+k<N)t+=ap*a[p+k];
    if(p-k>=0)t+=a[p-k]*ap;
    C[k]-=2*t; Cp[k]=(int16_t)C[k];}
  a[p]=-ap; av[p]=a[p]; avr[N-1-p]=a[p];
}



int bestE; int best[N];
static void save(const char*path){FILE*f=fopen(path,"w");for(int i=0;i<N;i++)fputc(best[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static long long d0[N], dd[N], ddd[N];
static int16_t C1[256], C2[256];
static void single_descent(void){
  while(1){
    deltas(d0,Cp);
    long long bd=0;int bp=-1;
    for(int p=0;p<N;p++) if(d0[p]<bd){bd=d0[p];bp=p;}
    if(bp<0)break;
    doflip(bp); E+=bd;
  }
}
static long long pair_scan(int*bi,int*bj){
  deltas(d0,Cp);
  long long best=0; *bi=-1;*bj=-1;
  for(int i=0;i<N;i++){
    int ap=a[i];C1[0]=0;
    for(int k=1;k<N;k++){int t=0;
      if(i+k<N)t+=ap*a[i+k];
      if(i-k>=0)t+=a[i-k]*ap;
      C1[k]=(int16_t)(Cp[k]-2*t);}
    for(int k=N;k<256;k++)C1[k]=0;
    av[i]=-av[i]; avr[N-1-i]=-avr[N-1-i];
    deltas(dd,C1);
    av[i]=-av[i]; avr[N-1-i]=-avr[N-1-i];
    for(int j=0;j<N;j++){ if(j==i)continue; long long c=d0[i]+dd[j]; if(c<best){best=c;*bi=i;*bj=j;} }
  }
  return best;
}
static void pair_descent(void){
  while(1){
    single_descent();
    int i,j; long long bd=pair_scan(&i,&j);
    if(bd>=0)break;
    doflip(i); doflip(j); E+=bd;
  }
}
static inline void flipstate(int j,const int16_t*Cpcur,int16_t*Cpnew){
  int aj=av[j]; Cpnew[0]=0;
  for(int k=1;k<N;k++){int t=0;
    if(j+k<N)t+=aj*av[j+k];
    if(j-k>=0)t+=av[j-k]*aj;
    Cpnew[k]=(int16_t)(Cpcur[k]-2*t);}
  for(int k=N;k<256;k++)Cpnew[k]=0;
}
static long long triple_scan(int*bi,int*bj,int*bk){
  deltas(d0,Cp);
  long long best=0;*bi=-1;*bj=-1;*bk=-1;
  for(int i=0;i<N;i++){
    flipstate(i,Cp,C1);
    av[i]=-av[i]; avr[N-1-i]=-avr[N-1-i];
    deltas(dd,C1);
    for(int j=0;j<N;j++){
      if(j==i)continue;
      flipstate(j,C1,C2);
      av[j]=-av[j]; avr[N-1-j]=-avr[N-1-j];
      deltas(ddd,C2);
      av[j]=-av[j]; avr[N-1-j]=-avr[N-1-j];
      for(int k=0;k<N;k++){
        if(k==i||k==j)continue;
        long long c=d0[i]+dd[j]+ddd[k];
        if(c<best){best=c;*bi=i;*bj=j;*bk=k;}
      }
    }
    av[i]=-av[i]; avr[N-1-i]=-avr[N-1-i];
  }
  return best;
}
int main(int argc,char**argv){
  double tl=atof(argv[1]);
  rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  FILE*fi=fopen(argv[3],"r");int c,k=0;
  while((c=fgetc(fi))!=EOF){if(c=='+'||c=='-'){a[k++]=(c=='+')?1:-1;if(k==N)break;}}
  fclose(fi);
  recompute(); bestE=(int)E; memcpy(best,a,sizeof a); save("/work/w/o_t.txt");
  clock_t t0=clock();
  long long scans=0, imps=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){
    pair_descent();
    if((int)E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save("/work/w/o_t.txt");}
    int i,j,kk; long long bd=triple_scan(&i,&j,&kk); scans++;
    if(bd<0){
      doflip(i);doflip(j);doflip(kk); E+=bd; imps++;
      long long chk=0;for(int k2=1;k2<N;k2++){int cc=0;for(int q=0;q+k2<N;q++)cc+=a[q]*a[q+k2];chk+=(long long)cc*cc;}
      if(chk!=E){fprintf(stderr,"BUG E=%lld chk=%lld\n",E,chk);return 1;}
      if((int)E<bestE){bestE=(int)E;memcpy(best,a,sizeof a);save("/work/w/o_t.txt");
        fprintf(stderr,"E=%d MF=%.4f t=%.1f scans=%lld\n",bestE,(double)N*N/(2.0*bestE),(double)(clock()-t0)/CLOCKS_PER_SEC,scans);}
    } else {
      // no triple improvement: perturb and retry
      int np=6+(int)(rnd()%20);
      for(int q=0;q<np;q++){int idx=(int)(rnd()%N);a[idx]=-a[idx];}
      recompute();
    }
  }
  fprintf(stderr,"RESULT scans=%lld imps=%lld best=%d MF=%.4f\n",scans,imps,bestE,(double)N*N/(2.0*bestE));
  save("/work/w/o_t.txt");
  return 0;
}

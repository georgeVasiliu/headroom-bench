#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 178
static int seq[4096];
static int P;

static long long energyOf(const int *s,int off,int per){
  static int a[N];
  for(int i=0;i<N;i++) a[i]=s[(off+i)%per];
  long long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; E+=(long long)c*c; }
  return E;
}

/* keep top results */
#define TOPK 12
static long long bestE[TOPK];
static int bestSeq[TOPK][N];
static char bestName[TOPK][64];
static void offer(long long E,const int*s,int off,int per,const char*name){
  int worst=-1; long long wv=-1;
  for(int i=0;i<TOPK;i++){ if(bestE[i]>wv){wv=bestE[i];worst=i;} }
  if(E<wv){
    bestE[worst]=E; for(int i=0;i<N;i++) bestSeq[worst][i]=s[(off+i)%per];
    snprintf(bestName[worst],64,"%s off=%d per=%d",name,off,per);
  }
}
static void scan(const int*s,int per,const char*name){
  for(int off=0;off<per;off++){ long long E=energyOf(s,off,per); offer(E,s,off,per,name); }
}

static int isprime(int x){ if(x<2) return 0; for(int d=2;d*d<=x;d++) if(x%d==0) return 0; return 1; }

static void legendre(int p,int zeroVal){
  /* seq[i] for i=0..p-1 ; index i corresponds to i (mod p) */
  P=p;
  for(int i=0;i<p;i++){
    if(i==0) seq[i]=zeroVal;
    else {
      /* legendre symbol */
      int ls=-1; long long x=i;
      for(long long t=1;t<=p;t++){ if((t*t)%p==x){ls=1;break;} }
      seq[i]=ls;
    }
  }
}
static void jacobi(int p,int q,int zeroVal){
  int per=p*q-1; P=per;
  for(int i=0;i<per;i++){
    int idx=i+1; /* 1..per */
    int ls=1;
    /* legendre of idx mod p */
    int rp=idx%p, rq=idx%q;
    int lp=0,lq=0;
    if(rp==0) lp=0; else { lp=-1; for(long long t=1;t<p;t++) if((t*t)%p==rp){lp=1;break;} }
    if(rq==0) lq=0; else { lq=-1; for(long long t=1;t<q;t++) if((t*t)%q==rq){lq=1;break;} }
    if(lp==0||lq==0) ls=zeroVal; else ls=lp*lq;
    seq[i]=ls;
  }
}
static void mseq(int k,int tapsMask){
  int per=(1<<k)-1; P=per;
  unsigned int st=1;
  for(int i=0;i<per;i++){
    seq[i]=(st&1)?1:-1;
    int fb=__builtin_parity(st&tapsMask);
    st=(st>>1)|((unsigned)fb<<(k-1));
  }
}

int main(void){
  for(int i=0;i<TOPK;i++) bestE[i]=(long long)1<<60;
  int primes[]={179,181,191,193,197,199,211,223,227,229,233,239,241,251,257,263};
  char nm[64];
  for(unsigned pi=0;pi<sizeof(primes)/sizeof(int);pi++){
    int p=primes[pi];
    for(int zv=-1;zv<=1;zv+=2){
      legendre(p,zv);
      snprintf(nm,64,"Leg%d/%d",p,zv);
      scan(seq,p,nm);
    }
  }
  /* jacobi with pq-1 >= 178 */
  int pp[]={3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157,163,167,173,179,181};
  int np=sizeof(pp)/sizeof(int);
  for(int i=0;i<np;i++)for(int j=i+1;j<np;j++){
    int per=pp[i]*pp[j]-1;
    if(per<178) continue;
    if(per>420) continue;
    for(int zv=-1;zv<=1;zv+=2){
      jacobi(pp[i],pp[j],zv);
      snprintf(nm,64,"Jac%d*%d/%d",pp[i],pp[j],zv);
      scan(seq,per,nm);
    }
  }
  /* m-sequences period 255 */
  for(unsigned t=1;t<256;t++){
    mseq(8,t); if(P!=255) continue; snprintf(nm,64,"M8/t%u",t); scan(seq,255,nm);
  }
  for(int i=0;i<TOPK;i++){
    printf("E=%lld  %s\n",bestE[i],bestName[i]);
  }
  /* write best */
  FILE*f=fopen("constr.txt","w");
  int bi=0; for(int i=1;i<TOPK;i++) if(bestE[i]<bestE[bi]) bi=i;
  for(int i=0;i<N;i++) fputc(bestSeq[bi][i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  printf("BEST E=%lld score=%lld\n",bestE[bi],(long long)(15842000000LL/bestE[bi]));
  return 0;
}

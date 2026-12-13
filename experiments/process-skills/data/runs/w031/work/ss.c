#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define n 179
#define NB (4*n+8)
static int abuf[NB];
#define A(i) abuf[(i)+2*n]
static int R[2*n+2], U[2*n+2], RA[n+4];
static long E;
static int dp[100], tabu[100];
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }
static int dRA[n+4];

static long directE(void){ long e=0; for(int k=1;k<n;k++){int c=0; for(int i=1;i+k<=n;i++)c+=A(i)*A(i+k); e+=(long)c*c;} return e; }

static void rebuild(void){
  for(int s=-n;s<=n;s++){int v=0; for(int i=1;i<=n;i++){int j=i+s; if(j>=1&&j<=n)v+=A(i)*A(j);} R[s+n]=v;}
  for(int s=0;s<=2*n;s++){int v=0; for(int i=1;i<=n;i++){int j=s-i; if(j>=1&&j<=n)v+=A(i)*A(j);} U[s]=v;}
  for(int p=1;p<=n;p++){int v=0; for(int k=-n+1;k<=n-1;k++){int j=p+k; if(j>=1&&j<=n)v+=R[k+n]*A(j);} RA[p]=v;}
  E=0; for(int k=1;k<n;k++) E+=(long)R[k+n]*R[k+n];
}
static void applyFlip(int q){
  int d=A(q);
  for(int p=1;p<=n;p++){int v=-2*d*(U[p+q]+2*R[p-q+n])+4*A(p); if(p!=q) v+=4*(A(p)+A(2*q-p)); dRA[p]=v;}
  for(int k=-n+1;k<=n-1;k++){ if(k) R[k+n]+=-2*d*(A(q-k)+A(q+k)); }
  for(int s=2;s<=2*n;s++){ if(s!=2*q) U[s]+=-4*d*A(s-q); }
  for(int p=1;p<=n;p++) RA[p]+=dRA[p];
  A(q)=-d;
}
static int singleDelta(int p){ return (int)(-4L*A(p)*(RA[p]-n*A(p))+4L*n-8+4*U[2*p]); }

static void symmetrize(void){
  for(int i=1;i<=(n+1)/2;i++){ int j=n+1-i; if(j!=i) A(j)= (i&1)? -A(i) : A(i); }
}
static void saveSeq(const int*seq,long e,const char*out){
  FILE*f=fopen(out,"w"); if(!f) return;
  for(int i=1;i<=n;i++) fputc(seq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  double tlimit=atof(argv[2]);
  const char*out=argv[3];
  int tb=argc>4?atoi(argv[4]):10;
  int tr=argc>5?atoi(argv[5]):10;
  int verify=argc>6?atoi(argv[6]):0;
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<20;i++) xr();
  memset(abuf,0,sizeof abuf);
  static int bestA[n+2]; long bestE=1000000000L;
  clock_t t0=clock();
  long totalIter=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
    for(int i=1;i<=n;i++) A(i)=0;
    for(int i=1;i<=(n+1)/2;i++) A(i)=(rnd(2))?1:-1;
    symmetrize(); rebuild();
    for(int i=1;i<=95;i++) tabu[i]=0;
    long it=0,lastImp=0;
    int M=(n+1)/2;
    while(1){
      for(int i=1;i<=M;i++){
        int j=n+1-i;
        if(j==i) dp[i]=singleDelta(i);
        else dp[i]=(int)((long)singleDelta(i)+singleDelta(j)+8L*A(i)*A(j)*(2*R[j-i+n]+U[i+j])
                 -16L*(A(j)*A(2*i-j)+A(i)*A(2*j-i))-32);
      }
      if(verify){
        long e0=directE();
        if(e0!=E){printf("E PRE %ld %ld\n",E,e0); return 1;}
        for(int i=1;i<=M;i++){ int j=n+1-i; A(i)=-A(i); if(j!=i)A(j)=-A(j);
          long e1=directE(); A(i)=-A(i); if(j!=i)A(j)=-A(j);
          if(e1-e0!=dp[i]){printf("DELTA MISMATCH i=%d fast=%d slow=%ld\n",i,dp[i],e1-e0); return 1;} }
      }
      long bd=1L<<60; int bi=-1,ties=0;
      for(int i=1;i<=M;i++){
        if(tabu[i]>it && E+dp[i]>=bestE) continue;
        if(dp[i]<bd){bd=dp[i];bi=i;ties=1;}
        else if(dp[i]==bd){ties++; if(rnd(ties)==0) bi=i;}
      }
      if(bi<0){ bi=1+rnd(M); bd=dp[bi]; }
      int j=n+1-bi;
      applyFlip(bi); if(j!=bi) applyFlip(j);
      E+=bd; it++; totalIter++;
      tabu[bi]=(int)(it+tb+rnd(tr+1));
      if(E<bestE){
        bestE=E; lastImp=it;
        for(int i=1;i<=n;i++) bestA[i]=A(i);
        saveSeq(bestA,bestE,out);
        fprintf(stderr,"E=%ld it=%ld t=%.1f\n",bestE,it,(double)(clock()-t0)/CLOCKS_PER_SEC);
      }
      if(it-lastImp>300*M) break;
      if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=tlimit) break;
    }
  }
  fprintf(stderr,"BEST %ld totalIter=%ld\n",bestE,totalIter);
  printf("%ld\n",bestE);
  return 0;
}

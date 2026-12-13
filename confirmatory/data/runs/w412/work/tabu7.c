#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define MAXN 256
static int n=178;
static int a[MAXN], C[MAXN], del[MAXN], bA[MAXN];
static long long E, bestE;
static int F[MAXN][MAXN];
static long long G[MAXN];
static long long H[MAXN][MAXN];
static uint64_t rs;
static char outfile[256];
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int ri(int m){ return (int)(rnd() % (uint64_t)m); }

static void computeC(void){
  E=0;
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c += a[i]*a[i+k]; C[k]=c; E += (long long)c*c; }
}
static void saveBest(void){
  for(int pass=0;pass<2;pass++){
    const char *fn = outfile;
    FILE *f=fopen(fn,"w"); if(!f) continue;
    for(int i=0;i<n;i++) fputc(bA[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
static void computeDeltas(void){
  const int base = 4*(n-1);
  for(int j=0;j<n;j++){
    int s=0,T=0;
    for(int i=0;i<j;i++) s += C[j-i]*a[i];
    for(int i=j+1;i<n;i++) s += C[i-j]*a[i];
    int m = (j < n-1-j) ? j : n-1-j;
    for(int k=1;k<=m;k++) T += a[j-k]*a[j+k];
    del[j] = -4*a[j]*s + base + 8*T;
  }
}
static void applyFlip(int j){
  int aj=a[j]; a[j]=-aj;
  for(int k=1;k<n;k++){
    int d=0;
    if(j-k>=0) d += a[j-k];
    if(j+k<n) d += a[j+k];
    d *= -2*aj;
    E += 2LL*C[k]*d + (long long)d*d;
    C[k] += d;
  }
}
static void buildFG(void){
  for(int x=0;x<n;x++) for(int k=1;k<n;k++){
    int v=0;
    if(x-k>=0) v += a[x-k];
    if(x+k<n) v += a[x+k];
    F[x][k] = -2*a[x]*v;
  }
  for(int x=0;x<n;x++){ long long g=0; for(int k=1;k<n;k++) g += 2LL*C[k]*F[x][k]; G[x]=g; }
  for(int x=0;x<n;x++) for(int y=x;y<n;y++){
    long long h=0; for(int k=1;k<n;k++) h += (long long)F[x][k]*F[y][k];
    H[x][y]=h;
  }
}
static inline long long deltaSet(const int *S, int ns){
  long long base=0;
  for(int t=0;t<ns;t++) base += G[S[t]] + H[S[t]][S[t]];
  for(int t=0;t<ns;t++) for(int u=t+1;u<ns;u++) base += 2*H[S[t]][S[u]];
  for(int t=0;t<ns;t++) for(int u=t+1;u<ns;u++){
    int k = S[u]-S[t];
    int first=1;
    for(int t2=0;t2<ns&&first;t2++) for(int u2=t2+1;u2<ns&&first;u2++)
      if(t2!=t||u2!=u){ if(S[u2]-S[t2]==k) first=0; }
    if(!first) continue;
    long long dlt=0;
    for(int t2=0;t2<ns;t2++) for(int u2=t2+1;u2<ns;u2++)
      if(S[u2]-S[t2]==k) dlt += 4LL*a[S[t2]]*a[S[u2]];
    long long dk=0;
    for(int v=0;v<ns;v++) dk += F[S[v]][k];
    base += 2LL*C[k]*dlt + 2*dk*dlt + dlt*dlt;
  }
  return base;
}
static void applySet(int *S,int ns){
  for(int t=0;t<ns;t++) a[S[t]] = -a[S[t]];
  computeC();
}

int main(int argc,char**argv){
  uint64_t seed=(argc>1)?strtoull(argv[1],0,10):1;
  double limit=(argc>2)?atof(argv[2]):10.0;
  int maxk=(argc>3)?atoi(argv[3]):3;
  const char *initf=(argc>4)?argv[4]:"solution.txt";
  rs = seed*88172645463325252ULL + 1234567ULL;
  for(int i=0;i<20;i++) rnd();
  snprintf(outfile,sizeof(outfile),"res_%llu.txt",(unsigned long long)seed);
  clock_t t0=clock();
  {
    FILE *f=fopen(initf,"r"); int i=0,c;
    if(f){ while((c=fgetc(f))!=EOF && i<n){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; } fclose(f); }
    if(i!=n) for(int t=0;t<n;t++) a[t]=(rnd()&1)?1:-1;
    computeC(); bestE=E; memcpy(bA,a,sizeof(int)*n);
    fprintf(stderr,"loaded E=%lld\n",bestE);
  }
  long long cyc=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < limit){
    cyc++;
    for(;;){
      computeDeltas();
      int bj=-1; long long bd=0;
      for(int j=0;j<n;j++) if(del[j]<bd){ bd=del[j]; bj=j; }
      if(bj<0) break;
      applyFlip(bj);
    }
    computeC();
    if(E<bestE){ bestE=E; memcpy(bA,a,sizeof(int)*n); saveBest();
      fprintf(stderr,"t=%.2f descent E=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE); fflush(stderr); }
    buildFG();
    int moved=0;
    /* 2-flip sweep */
    {
      long long bd=0; int bp=-1,bq=-1;
      for(int p=0;p<n;p++) for(int q=p+1;q<n;q++){
        int S[2]={p,q};
        long long d=deltaSet(S,2);
        if(d<bd){ bd=d; bp=p; bq=q; }
      }
      if(bp>=0){ int S[2]={bp,bq}; applySet(S,2); moved=1;
        if(E<bestE){ bestE=E; memcpy(bA,a,sizeof(int)*n); saveBest();
          fprintf(stderr,"t=%.2f 2flip E=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE); fflush(stderr); } }
    }
    if(!moved && maxk>=3){
      long long bd=0; int S[3]={-1,-1,-1};
      for(int p=0;p<n;p++) for(int q=p+1;q<n;q++) for(int r=q+1;r<n;r++){
        int T[3]={p,q,r};
        long long d=deltaSet(T,3);
        if(d<bd){ bd=d; S[0]=p; S[1]=q; S[2]=r; }
      }
      if(S[0]>=0){ applySet(S,3); moved=1;
        if(E<bestE){ bestE=E; memcpy(bA,a,sizeof(int)*n); saveBest();
          fprintf(stderr,"t=%.2f 3flip E=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,bestE); fflush(stderr); } }
    }
    if(!moved){
      memcpy(a,bA,sizeof(int)*n);
      int k=3+ri(5);
      for(int t=0;t<k;t++){ int j=ri(n); a[j]=-a[j]; }
      computeC();
    }
  }
  fprintf(stderr,"done bestE=%lld cycles=%lld\n",bestE,cyc);
  return 0;
}

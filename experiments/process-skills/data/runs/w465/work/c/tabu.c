#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
static int a[N+1];        /* 1..N, values +-1 */
static int p[3*N+4];      /* padded: p[N+i] = a[i] */
static int C[N];          /* C[1..N-1] */
static long long E;
static unsigned rs = 12345u;
static inline unsigned rnd(void){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs; }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
  for(int i=1;i<=N;i++) p[N+i]=a[i];
}
static inline int deltaE(int i){
  const int *pp = p + N + i;
  int ai=a[i]; int s=0;
  for(int k=1;k<N;k++){
    int t = pp[k] + pp[-k];
    int dc = -2*ai*t;
    s += 2*C[k]*dc + dc*dc;
  }
  return s;
}
static void do_flip(int i){
  int ai=a[i];
  const int *pp = p + N + i;
  for(int k=1;k<N;k++){
    int t = pp[k] + pp[-k];
    int dc = -2*ai*t;
    C[k]+=dc;
    E += 2*(long long)(C[k]-dc)*dc + (long long)dc*dc;
  }
  a[i]=-ai; p[N+i]=-ai;
}

int main(int argc,char**argv){
  double tlim = argc>1? atof(argv[1]) : 10.0;
  int skew = argc>2? atoi(argv[2]) : 0;
  if(argc>3) rs = (unsigned)strtoul(argv[3],0,10);
  clock_t t0=clock();
  long long bestE = (long long)1<<62;
  int best[N+1];
  int delta[N+1];
  int tabu[N+1];
  int tenure = skew? 12 : 22;
  long long iters=0, restarts=0;
  while(1){
    /* random init */
    for(int i=1;i<=N;i++){ a[i] = (rnd()&1)?1:-1; tabu[i]=0; }
    if(skew){ for(int i=1;i<=N/2;i++){ int j=N+1-i; a[j] = ((i&1)? -a[i] : a[i]); } }
    recompute();
    long long curE=E;
    long long localBest=curE;
    long long lastImp=0;
    long long stag = 3000;
    for(long long it=1;;it++){
      if((it&1023)==0){
        double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(el>tlim) goto done;
      }
      int bi=-1; long long bv=(long long)1<<62;
      int parity = skew? (int)(it&1) : -1; /* not used */
      (void)parity;
      if(skew){
        /* pair flips: positions i and N+1-i, i=1..N/2 */
        for(int i=1;i<=N/2;i++){
          int j=N+1-i;
          /* sequential delta: flip i then j */
          int d1 = deltaE(i);
          /* compute dc for i, then d2 with updated C */
          int ai=a[i];
          const int *pp=p+N+i;
          int dc1[N]; /* stack */
          for(int k=1;k<N;k++){ int t=pp[k]+pp[-k]; dc1[k]=-2*ai*t; }
          int aj=a[j];
          const int *pj=p+N+j;
          long long d2=0;
          for(int k=1;k<N;k++){
            int t=pj[k]+pj[-k];
            int dc2=-2*aj*t;
            long long ck = C[k]+dc1[k];
            d2 += 2*ck*dc2 + (long long)dc2*dc2;
          }
          long long tot = (long long)d1 + d2;
          /* correction at k0=|j-i| : true dC = dc1+dc2+4 ai aj */
          int k0 = j-i;
          if(k0>=1 && k0<N){
            long long corr = 4*(long long)ai*aj;
            long long del = (long long)dc1[k0] - 2*(long long)aj*(pj[k0]+pj[-k0]); /* dc1+dc2 */
            tot += 2*(long long)C[k0]*corr + 2*del*corr + corr*corr;
          }
          int tb = (tabu[i]>tabu[j])?tabu[i]:tabu[j];
          if(tb>it && curE+tot>=localBest) continue;
          if(tot<bv){ bv=tot; bi=i; }
        }
      } else {
        for(int i=1;i<=N;i++){
          if(tabu[i]>it && curE+delta[i]>=localBest) continue;
          int d = deltaE(i);
          if(d<bv){ bv=d; bi=i; }
        }
      }
      if(bi<0){ /* everything tabu: pick random */
        bi = 1 + (int)(rnd()%N);
        if(skew) bi = 1 + (int)(rnd()%(N/2));
        int j = N+1-bi;
        /* apply pair flip */
        do_flip(bi); curE=E; if(skew){ do_flip(j); curE=E; }
        continue;
      }
      if(skew){
        int j=N+1-bi;
        do_flip(bi); do_flip(j); curE=E;
        tabu[bi]= (int)(it+tenure); tabu[j]=(int)(it+tenure);
      } else {
        do_flip(bi); curE=E;
        tabu[bi]=(int)(it+tenure);
      }
      iters++;
      if(curE<localBest){ localBest=curE; lastImp=it; }
      if(curE<bestE){
        bestE=curE; for(int i=1;i<=N;i++) best[i]=a[i];
        fprintf(stderr,"t=%.1f it=%lld E=%lld score=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC, iters, bestE, 15842000000LL/bestE);
      }
      if(it-lastImp > stag){
        restarts++;
        break;
      }
    }
  }
done:
  printf("E=%lld score=%lld iters=%lld restarts=%lld\n",bestE,15842000000LL/bestE,iters,restarts);
  for(int i=1;i<=N;i++) putchar(best[i]>0?'+':'-');
  putchar('\n');
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}

import sys, os, subprocess, time
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 200
typedef unsigned long long u64;
static u64 rs;
static inline u64 rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static double BUDGET;
static int P[3*MAXN];          /* padded sequence, real data at P[MAXN..MAXN+n-1] */
static int C[MAXN];
static long energy_of(const int *a, int n){ long E=0; for(int k=1;k<n;k++){ long c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; E+=c*c; } return E; }
static void setup(const int *a, int n){ memset(P,0,sizeof(P)); for(int i=0;i<n;i++) P[MAXN+i]=a[i];
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; } }
/* energy after flipping j (and l if l>=0) */
static inline long eval_move(int n, int j, int l){
  const int *pj = P+MAXN+j; int aj2 = 2*pj[0]; long E=0;
  if(l<0){ for(int k=1;k<n;k++){ int c = C[k] - aj2*(pj[-k]+pj[k]); E += (long)c*c; } return E; }
  const int *pl = P+MAXN+l; int al2 = 2*pl[0];
  for(int k=1;k<n;k++){ int c = C[k] - aj2*(pj[-k]+pj[k]) - al2*(pl[-k]+pl[k]); E += (long)c*c; }
  int k0 = l>j? l-j : j-l;
  int c0 = C[k0] - aj2*(pj[-k0]+pj[k0]) - al2*(pl[-k0]+pl[k0]);
  int c1 = c0 + 4*pj[0]*pl[0];
  E += (long)c1*c1 - (long)c0*c0;
  return E;
}
static void apply_move(int n, int j, int l){
  int *pj = P+MAXN+j; int aj2 = 2*pj[0];
  for(int k=1;k<n;k++) C[k] -= aj2*(pj[-k]+pj[k]);
  pj[0] = -pj[0];
  if(l>=0){ int *pl = P+MAXN+l; int al2 = 2*pl[0];
    for(int k=1;k<n;k++) C[k] -= al2*(pl[-k]+pl[k]);
    pl[0] = -pl[0]; }
}
/* tabu search; a is in/out (best found). returns best energy */
static long tabu(int *a, int n, int (*mv)[2], int nm, long maxit, long stagn, int tmin, int text, long *iters_done){
  static long tab[MAXN]; setup(a,n);
  long E=0; for(int k=1;k<n;k++) E+=(long)C[k]*C[k];
  long bE=E, lastimp=0, it;
  for(int i=0;i<nm;i++) tab[i]=0;
  for(it=1; it<=maxit; it++){
    long best=-1; int bi=-1, ties=0;
    for(int i=0;i<nm;i++){
      long e = eval_move(n, mv[i][0], mv[i][1]);
      if(tab[i]>=it && e>=bE) continue;
      if(bi<0 || e<best){ best=e; bi=i; ties=1; }
      else if(e==best){ ties++; if(rnd()%ties==0) bi=i; }
    }
    if(bi<0){ bi = rnd()%nm; best = eval_move(n, mv[bi][0], mv[bi][1]); }
    apply_move(n, mv[bi][0], mv[bi][1]); E=best;
    tab[bi] = it + tmin + (text>0 ? (long)(rnd()%text) : 0);
    if(E<bE){ bE=E; lastimp=it; for(int i=0;i<n;i++) a[i]=P[MAXN+i]; }
    if(it-lastimp>stagn) break;
    if((it&1023)==0 && now()>BUDGET) break;
  }
  *iters_done += it;
  return bE;
}
static void save(const char *fn, const int *a, int n){ FILE *f=fopen(fn,"w"); for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc, char **argv){
  BUDGET = atof(argv[1]); rs = 88172645463325252ULL ^ (u64)atoll(argv[2])*0x9E3779B97F4A7C15ULL; if(!rs) rs=1;
  long gE = atol(argv[3]);            /* current best E at 178 */
  const char *solfn = argv[4]; const char *skfn = argv[5];
  long stagn = atol(argv[6]); int mode = atoi(argv[7]);   /* mode 0: skew177 + extend ; 1: full 178 only */
  double polfrac = atof(argv[8]);
  int n1=177, n=178, c=88;
  int mv1[MAXN][2], nm1=0; mv1[nm1][0]=c; mv1[nm1][1]=-1; nm1++;
  for(int i=1;i<=c;i++){ mv1[nm1][0]=c-i; mv1[nm1][1]=c+i; nm1++; }
  int mv2[MAXN][2]; for(int i=0;i<n;i++){ mv2[i][0]=i; mv2[i][1]=-1; }
  long bestSk=1L<<60, its1=0, its2=0; int runs=0, pols=0; double tpol=0;
  int a[MAXN], b[MAXN];
  while(now()<BUDGET){
    if(mode==1){
      for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
      long e = tabu(a,n,mv2,n,1L<<40,stagn,4,24,&its2); runs++;
      if(e<gE && energy_of(a,n)==e){ gE=e; save(solfn,a,n); printf("improved E178 %ld F %.4f t %.1f (full)\n", e, n*n/2.0/e, now()); fflush(stdout); }
      continue;
    }
    for(int i=0;i<=c;i++) a[c-i]=(rnd()&1)?1:-1;
    for(int i=1;i<=c;i++) a[c+i]=(i&1)? -a[c-i] : a[c-i];
    long e = tabu(a,n1,mv1,nm1,1L<<40,stagn,3,14,&its1); runs++;
    if(e<bestSk){ bestSk=e; save(skfn,a,n1); printf("skew177 E %ld F %.4f t %.1f run %d\n", e, n1*n1/2.0/e, now(), runs); fflush(stdout); }
    if(e <= bestSk*1.04 && tpol <= polfrac*now()+0.5){
      double t0=now(); pols++;
      for(int v=0; v<4; v++){
        if(v<2){ for(int i=0;i<n1;i++) b[i]=a[i]; b[n1]= v? 1:-1; }
        else { for(int i=0;i<n1;i++) b[i+1]=a[i]; b[0]= (v==2)? 1:-1; }
        long e0 = energy_of(b,n);
        long e2 = tabu(b,n,mv2,n,1L<<40,3000,4,24,&its2);
        if(e2<gE && energy_of(b,n)==e2){ gE=e2; save(solfn,b,n); printf("improved E178 %ld F %.4f t %.1f (from skew %ld, ext %ld)\n", e2, n*n/2.0/e2, now(), e, e0); fflush(stdout); }
      }
      tpol += now()-t0;
    }
  }
  printf("done runs %d pols %d its_skew %ld its_full %ld bestSk %ld gE %ld cpu %.1f\n", runs, pols, its1, its2, bestSk, gE, now());
  return 0;
}
'''
src = os.path.join(D, 'sk.c'); exe = os.path.join(D, 'sk_bin')
if not os.path.exists(exe) or open(src).read() != SRC if os.path.exists(src) else True:
    open(src, 'w').write(SRC)
    r = subprocess.run(['gcc', '-O3', '-march=native', '-o', exe, src], capture_output=True, text=True)
    print('gcc rc', r.returncode, r.stderr[:2000])
    if r.returncode: sys.exit(1)
s = ''.join(open(os.path.join(D, 'solution.txt')).read().split())
a = [1 if ch == '+' else -1 for ch in s]
gE = sum(sum(a[i] * a[i + k] for i in range(178 - k)) ** 2 for k in range(1, 178))
budget, seed, stagn, mode, polfrac = sys.argv[1:6]
subprocess.run([exe, budget, seed, str(gE), os.path.join(D, 'solution.txt'), os.path.join(D, 'skew177_%s.txt' % seed), stagn, mode, polfrac])
t = os.times()
print('python-side accounting: self %.1f children %.1f' % (t.user + t.system, t.children_user + t.children_system))

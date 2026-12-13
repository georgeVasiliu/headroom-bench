#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;
static unsigned long long rs = 88172645463325252ULL;
static int besta[N];
static long long bestE;
static double t_start;
static const char *OUT;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr() % (unsigned)n); }
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return (double)t.tv_sec + 1e-9*(double)t.tv_nsec; }

static void full_eval(void){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}
static int dk_arr[N];
static inline long long delta_flip(int j){
  long long de=0; int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    int dk=-2*aj*s;
    dk_arr[k]=dk;
    de += 2*(long long)C[k]*dk + (long long)dk*dk;
  }
  return de;
}
static inline void apply_flip(int j){
  for(int k=1;k<N;k++) C[k]+=dk_arr[k];
  a[j]=-a[j];
}
static void save(void){
  FILE*f=fopen(OUT,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void try_update(long long e){
  if(e<bestE){ bestE=e; memcpy(besta,a,sizeof(a)); save();
    printf("E=%lld F=%.3f t=%.1f\n", bestE, (double)N*N/(2.0*(double)bestE), now()-t_start);
    fflush(stdout); }
}

/* greedy 1-flip descent to local optimum */
static void polish(void){
  for(;;){
    long long bd=0; int bj=-1;
    for(int j=0;j<N;j++){
      long long de=delta_flip(j);
      if(de<bd){bd=de;bj=j;}
    }
    if(bj<0) break;
    delta_flip(bj); apply_flip(bj); E+=bd;
  }
}

static void rand_init(void){ for(int i=0;i<N;i++) a[i] = (xr()&1)?1:-1; full_eval(); }

/* Legendre-based init: prime p=179, truncate/rotate to N */
static int is_prime(int p){ if(p<2)return 0; for(int d=2;d*d<=p;d++) if(p%d==0) return 0; return 1; }
static void legendre_init(int p, int rot){
  /* a_i = chi(i+1+rot) for i=0..N-1 with p prime, chi quadratic character, chi(0)=1 (i.e. treat 0 -> +1) */
  int chi[512];
  for(int x=0;x<p;x++) chi[x] = 0;
  for(int x=1;x<p;x++) chi[(long long)x*x%p] = 1;
  for(int x=1;x<p;x++) if(chi[x]==0) chi[x]=-1;
  for(int i=0;i<N;i++){ int idx=(i+rot)%p; a[i] = (idx==0)? 1 : chi[idx]; }
  full_eval();
}

static void load_init(const char*fn){
  FILE*f=fopen(fn,"r"); int c, i=0;
  if(!f){ fprintf(stderr,"cannot open %s\n",fn); exit(1);} 
  while((c=fgetc(f))!=EOF && i<N){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; }
  fclose(f);
  for(;i<N;i++) a[i]=1;
  full_eval();
}

static void sa(double tlimit, long long cycleLen, double T0f, double T1f){
  int restarts=0; long long tot=0;
  while(now()-t_start < tlimit){
    if(restarts>0){
      /* restart: half random, half perturb best */
      if((xr()&1) && bestE>0){ memcpy(a,besta,sizeof(a)); full_eval();
        int nf = 1 + rndn(8);
        for(int t=0;t<nf;t++){ int j=rndn(N); long long de=delta_flip(j); apply_flip(j); E+=de; }
      } else rand_init();
    }
    double T0 = T0f*(double)N, T1 = T1f*(double)N;
    double lr = log(T1/T0);
    for(long long it=0; it<cycleLen; it++){
      double frac = (double)it/(double)cycleLen;
      double T = T0*exp(lr*frac);
      int j = rndn(N);
      long long de = delta_flip(j);
      if(de<=0 || rnd01() < exp(-(double)de/T)){
        apply_flip(j); E+=de;
        if(E<bestE) try_update(E);
      }
      tot++;

    }
    polish();
    if(E<bestE) try_update(E);
    restarts++;
  }
  printf("iters=%lld rate=%.0f/s restarts=%d\n",tot,tot/(now()-t_start),restarts);
}

static void init_start(int useBest, int nflips){
  if(useBest && bestE<((long long)1<<60)){
    memcpy(a,besta,sizeof(a)); full_eval();
    for(int t=0;t<nflips;t++){ int j=rndn(N); long long de=delta_flip(j); apply_flip(j); E+=de; }
  } else rand_init();
}

static void tabu(double tlimit, int tenure, long long runLen){
  long long tot=0;
  while(now()-t_start < tlimit){
    init_start((xr()%100)<75, 1+rndn(6));
    int tabu_until[N];
    for(int j=0;j<N;j++) tabu_until[j]=0;
    long long iter=0;
    double tchk=now();
    for(; iter<runLen; iter++){
      if((iter&255)==0 && now()-tchk>0.5){ tchk=now(); if(now()-t_start>=tlimit){ tot+=iter; goto done; } }
      long long bd=0; int bj=-1;
      for(int j=0;j<N;j++){
        long long de=delta_flip(j);
        if(tabu_until[j]>iter && !(E+de<bestE)) continue;
        if(bj<0 || de<bd || (de==bd && (xr()&1))){ bd=de; bj=j; }
      }
      if(bj<0){ bj=rndn(N); bd=delta_flip(bj); } else delta_flip(bj);
      apply_flip(bj); E+=bd;
      tabu_until[bj]=(int)(iter+tenure+rndn(tenure));
      if(E<bestE) try_update(E);
    }
    tot+=runLen;
    polish(); if(E<bestE) try_update(E);
  }
  done:
  printf("moves=%lld rate=%.0f/s\n",tot,tot/(now()-t_start));
}


/* exhaustive Gray-code descent over a random k-subset of positions */
static void subset_search(double tlimit,int k,long long stall_limit,int pert){
  int pos[40]; long long tot=0;
  int stall=0;
  while(now()-t_start<tlimit){
    if(stall>=stall_limit){
      /* perturb from best */
      memcpy(a,besta,sizeof(a)); full_eval();
      int nf=1+rndn(pert);
      for(int t=0;t<nf;t++){ int j=rndn(N); long long de=delta_flip(j); apply_flip(j); E+=de; }
      stall=0;
    }
    for(int i=0;i<k;i++){ int r,dup; do{ r=rndn(N); dup=0; for(int j=0;j<i;j++) if(pos[j]==r) dup=1; }while(dup); pos[i]=r; }
    long long Eb=E; unsigned bm=0; unsigned cur=0;
    unsigned lim=1u<<k;
    for(unsigned t=1;t<lim;t++){
      int b=__builtin_ctz(t); int j=pos[b];
      long long de=delta_flip(j); apply_flip(j); E+=de; cur^=1u<<b;
      if(E<Eb){ Eb=E; bm=t^(t>>1); }
    }
    for(int b=0;b<k;b++) if((cur>>b)&1){ int j=pos[b]; long long de=delta_flip(j); apply_flip(j); E+=de; }
    tot++;

    if(Eb<E){
      for(int b=0;b<k;b++) if((bm>>b)&1){ int j=pos[b]; long long de=delta_flip(j); apply_flip(j); E+=de; }
      if(E<bestE) try_update(E);
      stall=0;
    } else stall++;
  }
  printf("subsets=%lld rate=%.0f/s\n",tot,tot/(now()-t_start));
}


static void subset_descent(int k,int maxstall){
  int pos[40]; int stall=0;
  while(stall<maxstall){
    for(int i=0;i<k;i++){ int r,dup; do{ r=rndn(N); dup=0; for(int j=0;j<i;j++) if(pos[j]==r) dup=1; }while(dup); pos[i]=r; }
    long long Eb=E; unsigned bm=0,cur=0; unsigned lim=1u<<k;
    for(unsigned t=1;t<lim;t++){
      int b=__builtin_ctz(t); int j=pos[b];
      long long de=delta_flip(j); apply_flip(j); E+=de; cur^=1u<<b;
      if(E<Eb){ Eb=E; bm=t^(t>>1); }
    }
    for(int b=0;b<k;b++) if((cur>>b)&1){ int j=pos[b]; long long de=delta_flip(j); apply_flip(j); E+=de; }
    if(Eb<E){ for(int b=0;b<k;b++) if((bm>>b)&1){ int j=pos[b]; long long de=delta_flip(j); apply_flip(j); E+=de; }
      if(E<bestE) try_update(E); stall=0; }
    else stall++;
  }
}

int main(int argc,char**argv){
  /* usage: prog mode timelimit seed outfile [infile] [params] */
  if(argc<5){ fprintf(stderr,"usage: %s mode tlim seed out [in|-\n",argv[0]); return 1;}
  int mode=atoi(argv[1]);
  double tlim=atof(argv[2]);
  rs = 0x9E3779B97F4A7C15ULL ^ (unsigned long long)strtoull(argv[3],0,10)*0x2545F4914F6CDD1DULL;
  if(rs==0) rs=12345;
  OUT=argv[4];
  t_start=now();
  bestE = (long long)1<<62;
  if(argc>5 && strcmp(argv[5],"-")!=0) load_init(argv[5]);
  else rand_init();
  try_update(E);
  if(mode==1){ /* SA */
    long long cyc = (argc>6)? atoll(argv[6]) : 1000000;
    double T0 = (argc>7)? atof(argv[7]) : 10.0;
    double T1 = (argc>8)? atof(argv[8]) : 0.05;
    sa(tlim,cyc,T0,T1);
  } else if(mode==2){ /* tabu */
    int ten = (argc>6)? atoi(argv[6]) : 12;
    long long rl = (argc>7)? atoll(argv[7]) : 20000;
    tabu(tlim,ten,rl);
  } else if(mode==3){ /* legendre sweep + polish */
    for(int p=3;p<400;p++) if(is_prime(p)) for(int rot=0;rot<p;rot++){
      legendre_init(p,rot); polish(); if(E<bestE) try_update(E);
    }
  } else if(mode==5){
    int k=(argc>6)?atoi(argv[6]):12; long long sl=(argc>7)?atoll(argv[7]):300; int pe=(argc>8)?atoi(argv[8]):8;
    subset_search(tlim,k,sl,pe);
  } else if(mode==6){ /* legendre sweep + polish + subset descent */
    int plo=(argc>6)?atoi(argv[6]):3, phi=(argc>7)?atoi(argv[7]):400;
    int kk=(argc>8)?atoi(argv[8]):8;
    for(int p=plo;p<phi;p++) if(is_prime(p)) for(int rot=0;rot<p;rot++){
      if(now()-t_start>tlim) goto fin;
      legendre_init(p,rot); polish(); subset_descent(kk,5); if(E<bestE) try_update(E);
    }
    fin:;
  } else if(mode==9){ /* self-check */
    int bad=0;
    for(int t=0;t<2000;t++){
      long long e0=E;
      int j=rndn(N); long long de=delta_flip(j);
      apply_flip(j); E+=de;
      long long esave=E; full_eval();
      if(esave!=E){ bad++; }
      if(bad>3) break;
    }
    printf("check bad=%d E=%lld\n",bad,E);
    return 0;
  } else if(mode==4){ /* polish only */
    polish(); try_update(E);
  }
  printf("FINAL E=%lld F=%.4f score=%lld\n", bestE, (double)N*N/(2.0*(double)bestE),
         15842000000LL/bestE);
  return 0;
}

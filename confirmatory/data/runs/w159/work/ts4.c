#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
#define NM1 (N-1)
#define D2N (2*N-1)

static int a[N];
static int C[N];
static int D[D2N];
static int P[N];
static int tabu[N];
static long long E;
static uint64_t rs = 88172645463325252ULL;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void compute_all(void){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;}
  for(int s=0;s<D2N;s++){int c=0;int lo=s-N+1; if(lo<0)lo=0; int hi=s; if(hi>N-1)hi=N-1;
    for(int i=lo;i<=hi;i++)c+=a[i]*a[s-i]; D[s]=c;}
  for(int j=0;j<N;j++){int c=0;for(int k=1;k<N;k++){int s=0;if(j-k>=0)s+=a[j-k];if(j+k<N)s+=a[j+k];c+=C[k]*s;}P[j]=c;}
  long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;
}

static long long energy_of(const int*b){
  long long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=b[i]*b[i+k];e+=(long long)c*c;}
  return e;
}

static void savebest(const char*path,const int*b){
  FILE*f=fopen(path,"w"); if(!f)return;
  for(int i=0;i<N;i++) fputc(b[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int isprime(int p){ if(p<2)return 0; for(int d=2;d*d<=p;d++) if(p%d==0)return 0; return 1; }

/* build best truncated rotated Legendre start */
static long long legendre_start(void){
  static int chi[600], s[600], t[N];
  static const int plist[] = {179,181,191,193,197,199,211,223,227,229,233,239,241,251,257,263};
  int np = sizeof(plist)/sizeof(plist[0]);
  long long bestE = 1LL<<60;
  int bestseq[N]; for(int i=0;i<N;i++) bestseq[i]=1;
  for(int pi=0;pi<np;pi++){
    int p=plist[pi];
    if(!isprime(p)) continue;
    for(int i=0;i<p;i++) chi[i]=0;
    for(long long x=1;x<p;x++) chi[(x*x)%p]=1;
    for(int conv=0;conv<2;conv++){
      for(int i=0;i<p;i++){
        if(chi[i]==1) s[i]=1;
        else if(chi[i]==0) s[i]= conv? -1 : 1;
        else s[i]=-1;
      }
      for(int r=0;r<p;r++){
        for(int cut=0;cut<=p-N;cut++){
          for(int i=0;i<N;i++) t[i]=s[(r+cut+i)%p];
          long long e=energy_of(t);
          if(e<bestE){bestE=e;memcpy(bestseq,t,sizeof(t));}
        }
      }
    }
  }
  memcpy(a,bestseq,sizeof(bestseq));
  fprintf(stderr,"legendre start E=%lld\n",bestE);
  return bestE;
}

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10.0;
  unsigned seed = argc>2?(unsigned)strtoul(argv[2],0,10):12345;
  const char*outpath = argc>3?argv[3]:"best.txt";
  int tenure = argc>4?atoi(argv[4]):12;
  int tvar = argc>5?atoi(argv[5]):6;
  long long stall = argc>6?atoll(argv[6]):3000000;
  int pertp = argc>7?atoi(argv[7]):15;
  int startmode = argc>8?atoi(argv[8]):0; /* 0 = legendre, 1 = random */

  rs ^= (uint64_t)seed*2654435761u+1;
  for(int i=0;i<16;i++) xr();
  clock_t t0=clock();
  long long bestE;
  if(startmode==0){ bestE = legendre_start(); }
  else { for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1; bestE = energy_of(a); }
  int besta[N]; memcpy(besta,a,sizeof(a));
  savebest(outpath,besta);
  compute_all();
  long long iters=0, lastimp=0;
  while(1){
    if((iters&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    int bj=-1, btj=-1; long long bd=1LL<<60, btd=1LL<<60;
    const int base = 4*(N-2);
    for(int j=0;j<N;j++){
      long long d = -4LL*a[j]*P[j] + base + 4LL*D[2*j];
      if(tabu[j]>iters){
        if(d<btd){btd=d;btj=j;}
        if(!(E+d<bestE)) continue;
      }
      if(d<bd){bd=d;bj=j;}
    }
    int j; long long bd2;
    if(bj<0){ j=btj; bd2=btd; } else { j=bj; bd2=bd; }
    int am=a[j];
    {
      int nP[N];
      int qm = N-2+D[2*j];
      for(int jj=0;jj<N;jj++){
        if(jj==j) nP[jj] = P[jj] - 2*am*qm;
        else {
          int a2mj = (2*j-jj>=0 && 2*j-jj<N)? a[2*j-jj] : 0;
          nP[jj] = P[jj] - 4*am*C[abs(jj-j)] - 2*am*D[j+jj] + 8*a[jj] + 4*a2mj;
        }
      }
      memcpy(P,nP,sizeof(nP));
    }
    for(int s=0;s<D2N;s++){ int i=s-j; if(i>=0 && i<N && s!=2*j) D[s] -= 4*am*a[i]; }
    for(int k=1;k<N;k++){ int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k]; C[k] -= 2*am*s; }
    a[j]=-am;
    E += bd2;
    tabu[j] = (int)(iters + tenure + (int)(xr()%(unsigned)tvar));
    iters++;
    if(E<bestE){
      bestE=E; memcpy(besta,a,sizeof(a)); savebest(outpath,besta);
      lastimp=iters;
      fprintf(stderr,"it %lld E %lld\n",iters,bestE);
    }
    if(iters-lastimp > stall){
      memcpy(a,besta,sizeof(a));
      for(int t=0;t<pertp;t++){ int idx=(int)(xr()%N); a[idx]=-a[idx]; }
      compute_all();
      memset(tabu,0,sizeof(tabu));
      lastimp=iters;
    }
  }
  fprintf(stderr,"done iters %lld bestE %lld\n",iters,bestE);
  savebest(outpath,besta);
  return 0;
}

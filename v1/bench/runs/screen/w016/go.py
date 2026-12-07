import os, subprocess, sys, shutil
D = os.path.dirname(os.path.abspath(__file__))
secs = sys.argv[1] if len(sys.argv) > 1 else "30"
seed = sys.argv[2] if len(sys.argv) > 2 else "1"
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define POP 24
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>11);}
static int ap[3*N]; /* padded sequence, a[i]=ap[N+i] */
static int C[N];
static long curE;
static void setseq(const signed char*s){memset(ap,0,sizeof(ap));for(int i=0;i<N;i++)ap[N+i]=s[i];
  curE=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=ap[N+i]*ap[N+i+k];C[k]=c;curE+=(long)c*c;}C[0]=0;}
static long energy(const signed char*s){long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=s[i]*s[i+k];E+=(long)c*c;}return E;}
static inline long flipE(int j){const int*lo=ap+N+j,*hi=ap+N+j;int aj2=2*ap[N+j];int e=0;
  for(int k=1;k<N;k++){int c=C[k]-aj2*(lo[-k]+hi[k]);e+=c*c;}return e;}
static inline void doflip(int j){int aj2=2*ap[N+j];for(int k=1;k<N;k++)C[k]-=aj2*(ap[N+j-k]+ap[N+j+k]);ap[N+j]=-ap[N+j];}
static long gbest=1L<<60;static char outpath[4096];
static void save(const signed char*s,long E){if(E>=gbest)return;gbest=E;char tmp[4200];snprintf(tmp,sizeof tmp,"%s.tmp",outpath);
  FILE*f=fopen(tmp,"w");for(int i=0;i<N;i++)fputc(s[i]>0?'+':'-',f);fputc('\n',f);fclose(f);rename(tmp,outpath);
  fprintf(stderr,"best E=%ld F=%.4f t=%.1f\n",E,N*N/(2.0*E),(double)clock()/CLOCKS_PER_SEC);}
/* tabu search from s; returns best E, s overwritten with best */
static long ts(signed char*s,int maxit){static int tabu[N];signed char b[N];setseq(s);long bE=curE;memcpy(b,s,N);
  for(int i=0;i<N;i++)tabu[i]=0;int minT=maxit/10,ext=maxit/50+1;
  for(int it=1;it<=maxit;it++){long be=1L<<60;int bj=-1,nt=0;
    for(int j=0;j<N;j++){long e=flipE(j);if(tabu[j]>=it&&e>=bE)continue;
      if(e<be){be=e;bj=j;nt=1;}else if(e==be){nt++;if(rnd()%nt==0)bj=j;}}
    if(bj<0)continue;doflip(bj);curE=be;tabu[bj]=it+minT+rnd()%ext;
    if(be<bE){bE=be;for(int i=0;i<N;i++)b[i]=ap[N+i];}}
  memcpy(s,b,N);save(s,bE);return bE;}
static int leg(int x,int p){x%=p;if(x==0)return 1;int r=1,b=x,e=(p-1)/2;while(e){if(e&1)r=r*b%p;b=b*b%p;e>>=1;}return r==1?1:-1;}
int main(int argc,char**argv){double T=atof(argv[1]);rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  snprintf(outpath,sizeof outpath,"%s",argv[3]);const char*poppath=argv[4];
  static signed char pop[POP][N];long pe[POP];int np=0;
  /* existing solution */
  {FILE*f=fopen(outpath,"r");if(f){signed char s[N];int n=0,c;while((c=fgetc(f))!=EOF&&n<N){if(c=='+')s[n++]=1;else if(c=='-')s[n++]=-1;}fclose(f);
    if(n==N){gbest=energy(s);memcpy(pop[np],s,N);pe[np++]=gbest;fprintf(stderr,"loaded E=%ld\n",gbest);}}}
  {FILE*f=fopen(poppath,"r");if(f){int c,n=0;signed char s[N];while((c=fgetc(f))!=EOF){if(c=='+')s[n++]=1;else if(c=='-')s[n++]=-1;
      if(n==N){n=0;if(np<POP){long E=energy(s);int dup=0;for(int q=0;q<np;q++)if(pe[q]==E)dup=1;if(!dup){memcpy(pop[np],s,N);pe[np++]=E;}}}}fclose(f);}}
  if(np<POP/2){ /* Legendre seeds */
    int ps[]={163,167,173,179,181,191};
    static signed char cand[12][N];long ce[12];int nc=0;
    for(int pi=0;pi<6;pi++){int p=ps[pi];for(int r=0;r<p;r++){signed char s[N];for(int i=0;i<N;i++)s[i]=leg(i+r,p);long E=energy(s);
      int pos=nc<12?nc:-1;if(pos<0){int w=0;for(int q=1;q<12;q++)if(ce[q]>ce[w])w=q;if(E<ce[w])pos=w;}else nc++;
      if(pos>=0){memcpy(cand[pos],s,N);ce[pos]=E;}}}
    for(int q=0;q<nc&&np<POP;q++){fprintf(stderr,"legendre seed E=%ld\n",ce[q]);long E=ts(cand[q],400);memcpy(pop[np],cand[q],N);pe[np++]=E;}
  }
  while(np<POP){signed char s[N];for(int i=0;i<N;i++)s[i]=(rnd()&1)?1:-1;long E=ts(s,400);memcpy(pop[np],s,N);pe[np++]=E;}
  long iters=0;
  while((double)clock()/CLOCKS_PER_SEC<T){iters++;
    int a=rnd()%POP,b=rnd()%POP;if(pe[b]<pe[a])a=b;
    int c=rnd()%POP,d=rnd()%POP;if(pe[d]<pe[c])c=d;
    signed char s[N];unsigned mode=rnd()%10;
    if(mode<4&&a!=c){ /* uniform crossover */ for(int i=0;i<N;i++)s[i]=(rnd()&1)?pop[a][i]:pop[c][i];}
    else if(mode<6&&a!=c){int cut=1+rnd()%(N-1);for(int i=0;i<N;i++)s[i]=i<cut?pop[a][i]:pop[c][i];}
    else{memcpy(s,pop[a],N);int nf=2+rnd()%10;for(int q=0;q<nf;q++){int j=rnd()%N;s[j]=-s[j];}}
    if(rnd()%3==0){int j=rnd()%N;s[j]=-s[j];}
    int maxit=N/2+rnd()%(N*3);
    long E=ts(s,maxit);
    int dup=0;for(int q=0;q<POP;q++)if(pe[q]==E)dup=1;
    if(!dup){int w=0;for(int q=1;q<POP;q++)if(pe[q]>pe[w])w=q;if(E<pe[w]){memcpy(pop[w],s,N);pe[w]=E;}}
  }
  FILE*f=fopen(poppath,"w");for(int q=0;q<POP;q++){for(int i=0;i<N;i++)fputc(pop[q][i]>0?'+':'-',f);fputc('\n',f);}fclose(f);
  long mn=pe[0],mx=pe[0];for(int q=0;q<POP;q++){if(pe[q]<mn)mn=pe[q];if(pe[q]>mx)mx=pe[q];}
  fprintf(stderr,"iters=%ld pop E range %ld..%ld gbest=%ld\n",iters,mn,mx,gbest);return 0;}
'''
gcc = shutil.which("gcc") or shutil.which("cc")
if not gcc:
    print("NO COMPILER"); sys.exit(1)
exe = os.path.join(D, "labs")
if not os.path.exists(exe):
    with open(os.path.join(D, "labs.c"), "w") as f:
        f.write(SRC)
    r = subprocess.run([gcc, "-O3", "-march=native", "-o", exe, os.path.join(D, "labs.c")], capture_output=True, text=True)
    print(r.stdout, r.stderr)
    if r.returncode: sys.exit(1)
r = subprocess.run([exe, secs, seed, os.path.join(D, "solution.txt"), os.path.join(D, "pop.txt")], capture_output=True, text=True)
print(r.stdout[-3000:], r.stderr[-3000:])

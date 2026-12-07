import os, subprocess, sys, shutil
D = os.path.dirname(os.path.abspath(__file__))
secs, seed, mode, L = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4]
SRC = r'''
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MX 180
#define T178 178
#define POP 24
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>11);}
static int N;
static int ap[3*MX];
static int C[MX];
static long curE;
static void setseq(const signed char*s){memset(ap,0,sizeof(ap));for(int i=0;i<N;i++)ap[MX+i]=s[i];
  curE=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=ap[MX+i]*ap[MX+i+k];C[k]=c;curE+=(long)c*c;}C[0]=0;}
static long energyn(const signed char*s,int n){long E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=s[i]*s[i+k];E+=(long)c*c;}return E;}
static inline long flipE(int j){const int*p=ap+MX+j;int aj2=2*p[0];int e=0;
  for(int k=1;k<N;k++){int c=C[k]-aj2*(p[-k]+p[k]);e+=c*c;}return e;}
static inline void doflip(int j){int*p=ap+MX+j;int aj2=2*p[0];for(int k=1;k<N;k++)C[k]-=aj2*(p[-k]+p[k]);p[0]=-p[0];}
/* skew pair move i>=1 around centre m */
static inline long pairE(int m,int i){const int*p=ap+MX+m-i,*q=ap+MX+m+i;int a2=2*p[0],b2=2*q[0];int e=0;
  for(int k=2;k<N;k+=2){int c=C[k]-a2*(p[-k]+p[k])-b2*(q[-k]+q[k]);e+=c*c;}
  int k=2*i;int c0=C[k]-a2*(p[-k]+p[k])-b2*(q[-k]+q[k]);int c1=c0+a2*b2;e+=c1*c1-c0*c0;return e;}
static inline void dopair(int m,int i){int*p=ap+MX+m-i,*q=ap+MX+m+i;int a2=2*p[0],b2=2*q[0];
  for(int k=2;k<N;k+=2)C[k]-=a2*(p[-k]+p[k])+b2*(q[-k]+q[k]);C[2*i]+=a2*b2;p[0]=-p[0];q[0]=-q[0];}
static long gbest=1L<<60;static char outpath[4096];
static void save(const signed char*s,long E){if(E>=gbest)return;gbest=E;char tmp[4200];snprintf(tmp,sizeof tmp,"%s.tmp",outpath);
  FILE*f=fopen(tmp,"w");for(int i=0;i<T178;i++)fputc(s[i]>0?'+':'-',f);fputc('\n',f);fclose(f);rename(tmp,outpath);
  fprintf(stderr,"best E=%ld F=%.4f t=%.1f\n",E,T178*T178/(2.0*E),(double)clock()/CLOCKS_PER_SEC);}
static long ts(signed char*s,int maxit,int skew){static int tabu[MX];signed char b[MX];setseq(s);long bE=curE;memcpy(b,s,N);
  int m=N/2;int nm=skew?m+1:N;
  for(int i=0;i<MX;i++)tabu[i]=0;int minT=maxit/10,ext=maxit/50+1;
  if(skew){if(minT>nm/4)minT=nm/4;}
  for(int it=1;it<=maxit;it++){long be=1L<<60;int bj=-1,nt=0;
    for(int j=0;j<nm;j++){long e=skew?(j==0?flipE(m):pairE(m,j)):flipE(j);if(tabu[j]>=it&&e>=bE)continue;
      if(e<be){be=e;bj=j;nt=1;}else if(e==be){nt++;if(rnd()%nt==0)bj=j;}}
    if(bj<0)continue;
    if(skew){if(bj==0)doflip(m);else dopair(m,bj);}else doflip(bj);
    curE=be;tabu[bj]=it+minT+rnd()%ext;
    if(be<bE){bE=be;for(int i=0;i<N;i++)b[i]=ap[MX+i];}}
  memcpy(s,b,N);if(!skew&&N==T178)save(s,bE);return bE;}
static signed char pool[POP][MX];static long pe[POP];static int np=0;
static void pool_add(const signed char*s,long E){for(int q=0;q<np;q++)if(pe[q]==E)return;
  if(np<POP){memcpy(pool[np],s,T178);pe[np++]=E;return;}
  int w=0;for(int q=1;q<POP;q++)if(pe[q]>pe[w])w=q;if(E<pe[w]){memcpy(pool[w],s,T178);pe[w]=E;}}
static long poolworst(){if(np<POP)return 1L<<60;long w=pe[0];for(int q=1;q<POP;q++)if(pe[q]>w)w=pe[q];return w;}
static long dbest=1L<<60;
static void derive(const signed char*s,int L){signed char c[6][MX];int nc=0;
  if(L==179){memcpy(c[nc++],s,178);memcpy(c[nc++],s+1,178);}
  else if(L==177){for(int e=-1;e<=1;e+=2){memcpy(c[nc],s,177);c[nc][177]=e;nc++;c[nc][0]=e;memcpy(c[nc]+1,s,177);nc++;}}
  else return;
  int saveN=N;N=T178;
  for(int q=0;q<nc;q++){long E=energyn(c[q],T178);
    if(E<dbest*1.12||E<poolworst()){long E2=ts(c[q],80,0);if(E2<dbest){dbest=E2;fprintf(stderr,"derived E=%ld (pre %ld)\\n",E2,E);}pool_add(c[q],E2);}}
  N=saveN;}
int main(int argc,char**argv){double T=atof(argv[1]);rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;for(int i=0;i<20;i++)rnd();
  snprintf(outpath,sizeof outpath,"%s",argv[3]);const char*poppath=argv[4];int mode=atoi(argv[5]);int L=atoi(argv[6]);
  {FILE*f=fopen(outpath,"r");if(f){signed char s[MX];int n=0,c;while((c=fgetc(f))!=EOF&&n<T178){if(c=='+')s[n++]=1;else if(c=='-')s[n++]=-1;}fclose(f);
    if(n==T178){gbest=energyn(s,T178);pool_add(s,gbest);fprintf(stderr,"loaded E=%ld\n",gbest);}}}
  {FILE*f=fopen(poppath,"r");if(f){int c,n=0;signed char s[MX];while((c=fgetc(f))!=EOF){if(c=='+')s[n++]=1;else if(c=='-')s[n++]=-1;
      if(n==T178){n=0;pool_add(s,energyn(s,T178));}}fclose(f);}}
  long iters=0;
  if(mode==1){ /* skew-symmetric search at odd length L, derive length-178 candidates */
    N=L;int m=L/2;
    #define SP 16
    static signed char sp[SP][MX];long se[SP];
    for(int q=0;q<SP;q++){signed char h[MX];for(int i=0;i<=m;i++)h[i]=(rnd()&1)?1:-1;
      for(int i=0;i<=m;i++){sp[q][m-i]=h[i];sp[q][m+i]=(i&1)?-h[i]:h[i];}
      se[q]=ts(sp[q],300,1);derive(sp[q],L);}
    long sbest=1L<<60;
    while((double)clock()/CLOCKS_PER_SEC<T){iters++;
      int a=rnd()%SP,b=rnd()%SP;if(se[b]<se[a])a=b;
      int c=rnd()%SP,d=rnd()%SP;if(se[d]<se[c])c=d;
      signed char h[MX],s[MX];unsigned md=rnd()%10;
      if(md<5&&a!=c){for(int i=0;i<=m;i++)h[i]=(rnd()&1)?sp[a][m-i]:sp[c][m-i];}
      else{for(int i=0;i<=m;i++)h[i]=sp[a][m-i];int nf=2+rnd()%6;for(int q=0;q<nf;q++){int j=rnd()%(m+1);h[j]=-h[j];}}
      if(rnd()%3==0){int j=rnd()%(m+1);h[j]=-h[j];}
      for(int i=0;i<=m;i++){s[m-i]=h[i];s[m+i]=(i&1)?-h[i]:h[i];}
      long E=ts(s,m/2+rnd()%(3*m),1);
      if(E<sbest){sbest=E;fprintf(stderr,"skew L=%d E=%ld F=%.4f t=%.1f\n",L,E,L*L/(2.0*E),(double)clock()/CLOCKS_PER_SEC);}
      derive(s,L);
      int dup=0;for(int q=0;q<SP;q++)if(se[q]==E)dup=1;
      if(!dup){int w=0;for(int q=1;q<SP;q++)if(se[q]>se[w])w=q;if(E<se[w]){memcpy(sp[w],s,L);se[w]=E;}}
    }
  } else {
    N=T178;
    while(np<POP){signed char s[MX];for(int i=0;i<N;i++)s[i]=(rnd()&1)?1:-1;long E=ts(s,400,0);pool_add(s,E);}
    while((double)clock()/CLOCKS_PER_SEC<T){iters++;
      int a=rnd()%POP,b=rnd()%POP;if(pe[b]<pe[a])a=b;
      int c=rnd()%POP,d=rnd()%POP;if(pe[d]<pe[c])c=d;
      signed char s[MX];unsigned md=rnd()%10;
      if(md<2&&a!=c){for(int i=0;i<N;i++)s[i]=(rnd()&1)?pool[a][i]:pool[c][i];}
      else if(md<3&&a!=c){int cut=1+rnd()%(N-1);for(int i=0;i<N;i++)s[i]=i<cut?pool[a][i]:pool[c][i];}
      else{memcpy(s,pool[a],N);int nf=2+rnd()%8;for(int q=0;q<nf;q++){int j=rnd()%N;s[j]=-s[j];}}
      long E=ts(s,N/2+rnd()%(N*2),0);
      pool_add(s,E);
    }
  }
  FILE*f=fopen(poppath,"w");for(int q=0;q<np;q++){for(int i=0;i<T178;i++)fputc(pool[q][i]>0?'+':'-',f);fputc('\n',f);}fclose(f);
  long mn=pe[0],mx=pe[0];for(int q=0;q<np;q++){if(pe[q]<mn)mn=pe[q];if(pe[q]>mx)mx=pe[q];}
  fprintf(stderr,"iters=%ld pool E range %ld..%ld gbest=%ld\n",iters,mn,mx,gbest);return 0;}
'''
gcc = shutil.which("gcc") or shutil.which("cc")
exe = os.path.join(D, "labs2")
if not os.path.exists(exe):
    with open(os.path.join(D, "labs2.c"), "w") as f:
        f.write(SRC)
    r = subprocess.run([gcc, "-O3", "-march=native", "-o", exe, os.path.join(D, "labs2.c")], capture_output=True, text=True)
    print(r.stdout, r.stderr)
    if r.returncode: sys.exit(1)
r = subprocess.run([exe, secs, seed, os.path.join(D, "solution.txt"), os.path.join(D, "pop.txt"), mode, L], capture_output=True, text=True)
print(r.stdout[-2500:], r.stderr[-2500:])

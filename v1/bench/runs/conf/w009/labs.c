// Notes (reformulate-first):
// R1 raw +-1 sequence, 2^178, single flips.  R2 generating rule (rotated Legendre + append): tiny space, caps at F~6.3.
// R3 transformation of a known-good object: skew-symmetric sequence of odd length 177 (space 2^89, odd C_k vanish
//    identically), then insert one element and polish unrestricted. Chosen: R3, relaxed to R1 at the end.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define OFF 256
static int ap[3*OFF]; static int *a = ap+OFF; static int C[OFF]; static int N;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (unsigned)(rs>>11);}
static double now(void){return (double)clock()/CLOCKS_PER_SEC;}
static long compC(void){long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long)c*c;}return E;}
static inline long evalmove(int j,int j2){
  long E=0;int aj=a[j];
  if(j2==j){for(int k=1;k<N;k++){int c=C[k]-2*aj*(a[j+k]+a[j-k]);E+=c*c;}}
  else{int b=a[j2];int d=abs(j2-j);
    for(int k=1;k<N;k++){int c=C[k]-2*(aj*(a[j+k]+a[j-k])+b*(a[j2+k]+a[j2-k]));if(k==d)c+=4*aj*b;E+=c*c;}}
  return E;}
static void setseq(const int*s,int n){memset(ap,0,sizeof(ap));N=n;for(int i=0;i<n;i++)a[i]=s[i];}
// tabu search; skew: moves are pairs (j,N-1-j). returns best E, best seq in bs
static long mism=0;
static long tabu(int skew,int stall,double tend,int*bs){
  int nm=skew?(N/2+1):N;static long tb[OFF];for(int i=0;i<nm;i++)tb[i]=0;
  long E=compC(),best=E;memcpy(bs,a,sizeof(int)*N);long it=0,last=0;
  int minT=nm/10+1,exT=nm/8+1;
  while(it-last<stall){
    it++; if((it&63)==0&&now()>tend)break;
    long bE=-1;int bj=-1,cnt=0;
    for(int j=0;j<nm;j++){int j2=skew?N-1-j:j;long e=evalmove(j,j2);
      if(tb[j]>it&&e>=best)continue;
      if(bj<0||e<bE){bE=e;bj=j;cnt=1;}else if(e==bE){cnt++;if(rnd()%cnt==0)bj=j;}}
    if(bj<0)continue;
    int j2=skew?N-1-bj:bj;a[bj]=-a[bj];if(j2!=bj)a[j2]=-a[j2];
    E=compC();if(E!=bE)mism++;tb[bj]=it+minT+rnd()%exT;
    if(E<best){best=E;last=it;memcpy(bs,a,sizeof(int)*N);}
  }
  return best;}
#define PS 10
static int pool[PS][OFF];static long poolE[PS];static int pn=0;
static void pool_add(const int*s,long E,int n){
  for(int i=0;i<pn;i++)if(poolE[i]==E)return;
  int w;if(pn<PS)w=pn++;else{w=0;for(int i=1;i<pn;i++)if(poolE[i]>poolE[w])w=i;if(poolE[w]<=E)return;}
  poolE[w]=E;memcpy(pool[w],s,sizeof(int)*n);}
static void save(const char*path,const int*s,int n){FILE*f=fopen(path,"w");if(!f)return;for(int i=0;i<n;i++)fputc(s[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
long run(double tA,double tB,unsigned long long seed,long curE,const char*path,int stallA,int stallB){
  rs^=seed*0x9E3779B97F4A7C15ULL; for(int i=0;i<20;i++)rnd();
  int s[OFF],bs[OFF];double t0=now();int n=177,m=n/2;long runs=0;long bestA=1L<<60;
  while(now()<t0+tA){
    if(pn>0&&(rnd()&1)){int p=rnd()%pn;memcpy(s,pool[p],sizeof(int)*n);
      int f=3+rnd()%12;for(int q=0;q<f;q++){int j=rnd()%(m+1);s[j]=-s[j];if(n-1-j!=j)s[n-1-j]=-s[n-1-j];}}
    else{for(int i=0;i<=m;i++)s[i]=(rnd()&1)?1:-1;for(int i=1;i<=m;i++)s[m+i]=((i&1)?-1:1)*s[m-i];}
    setseq(s,n);long E=tabu(1,stallA,t0+tA,bs);runs++;pool_add(bs,E,n);
    if(E<bestA){bestA=E;printf("A t=%.1f runs=%ld E177=%ld F=%.3f\n",now()-t0,runs,E,177.0*177/(2.0*E));fflush(stdout);}
  }
  // phase B: extend to 178 and polish unrestricted
  long gbest=curE;int g[OFF];int have=0;double tB0=now();int n2=178;long r=0;
  int ext[PS][OFF];long extE[PS];
  for(int p=0;p<pn;p++){long be=1L<<60;int t[OFF];
    for(int pos=0;pos<=n;pos++)for(int sg=-1;sg<=1;sg+=2){
      for(int i=0;i<pos;i++)t[i]=pool[p][i];t[pos]=sg;for(int i=pos;i<n;i++)t[i+1]=pool[p][i];
      setseq(t,n2);long e=compC();if(e<be){be=e;memcpy(ext[p],t,sizeof(int)*n2);}}
    extE[p]=be;printf("ext pool E177=%ld -> E178=%ld\n",poolE[p],be);
    if(be<gbest){gbest=be;memcpy(g,ext[p],sizeof(int)*n2);have=1;save(path,g,n2);}}
  fflush(stdout);
  while(now()<tB0+tB){
    if(r<pn){memcpy(s,ext[r],sizeof(int)*n2);}
    else if(have&&(rnd()%4)){memcpy(s,g,sizeof(int)*n2);int f=2+rnd()%10;for(int q=0;q<f;q++){int j=rnd()%n2;s[j]=-s[j];}}
    else if(pn>0){int p=rnd()%pn;memcpy(s,ext[p],sizeof(int)*n2);int f=2+rnd()%10;for(int q=0;q<f;q++){int j=rnd()%n2;s[j]=-s[j];}}
    else{for(int i=0;i<n2;i++)s[i]=(rnd()&1)?1:-1;}
    r++;setseq(s,n2);long E=tabu(0,stallB,tB0+tB,bs);
    if(E<gbest){gbest=E;memcpy(g,bs,sizeof(int)*n2);have=1;save(path,g,n2);
      printf("B t=%.1f r=%ld E178=%ld F=%.3f\n",now()-tB0,r,E,178.0*178/(2.0*E));fflush(stdout);}
  }
  printf("mism=%ld\n",mism);printf("done runsA=%ld runsB=%ld best=%ld\n",runs,r,gbest);fflush(stdout);
  return gbest;}

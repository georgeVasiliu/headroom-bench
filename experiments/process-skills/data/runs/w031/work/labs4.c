#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 178
#define NB (4*N+8)
static int abuf[NB];
#define A(i) abuf[(i)+2*N]
static int R[2*N+2], U[2*N+2], RA[N+4];
static long E;
static int delta[N+4];
static int tabu[N+4];

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }

static void rebuild(void){
  for(int s=-N;s<=N;s++){
    int v=0;
    for(int i=1;i<=N;i++){ int j=i+s; if(j>=1&&j<=N) v+=A(i)*A(j); }
    R[s+N]=v;
  }
  for(int s=0;s<=2*N;s++){
    int v=0;
    for(int i=1;i<=N;i++){ int j=s-i; if(j>=1&&j<=N) v+=A(i)*A(j); }
    U[s]=v;
  }
  for(int p=1;p<=N;p++){
    int v=0;
    for(int k=-N+1;k<=N-1;k++){ int j=p+k; if(j>=1&&j<=N) v+=R[k+N]*A(j); }
    RA[p]=v;
  }
  E=0;
  for(int k=1;k<N;k++) E+=(long)R[k+N]*R[k+N];
}

static void saveBest(const int*b,long e,const char*out){
  FILE*f=fopen(out,"w"); if(!f) return;
  for(int i=1;i<=N;i++) fputc(b[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static long bestEglobal;
static int bestAglobal[N+2];
static const char *outfile;

/* improve current A with tabu search; returns best E found; A set to that best solution */
static long tabuImprove(long noimp, int tb, int tr, double tend, clock_t t0){
  static int bestA[N+2];
  long bestE=E;
  for(int i=1;i<=N;i++) bestA[i]=A(i);
  for(int i=1;i<=N;i++) tabu[i]=0;
  long it=0,lastImp=0;
  static int dRA[N+4];
  while(1){
    for(int p=1;p<=N;p++)
      delta[p]=(int)(-4L*A(p)*(RA[p]-N*A(p)) + 4L*N - 8 + 4*U[2*p]);
    long bd=1L<<60; int bp=-1,ties=0;
    for(int p=1;p<=N;p++){
      if(tabu[p]>it && E+delta[p]>=bestEglobal) continue;
      if(delta[p]<bd){ bd=delta[p]; bp=p; ties=1; }
      else if(delta[p]==bd){ ties++; if(rnd(ties)==0) bp=p; }
    }
    if(bp<0){ bp=1+rnd(N); bd=delta[bp]; }
    int q=bp, d=A(q);
    for(int p=1;p<=N;p++){ int v=-2*d*(U[p+q]+2*R[p-q+N])+4*A(p); if(p!=q) v+=4*(A(p)+A(2*q-p)); dRA[p]=v; }
    for(int k=-N+1;k<=N-1;k++){ if(k) R[k+N]+=-2*d*(A(q-k)+A(q+k)); }
    for(int s=2;s<=2*N;s++){ if(s!=2*q) U[s]+=-4*d*A(s-q); }
    for(int p=1;p<=N;p++) RA[p]+=dRA[p];
    A(q)=-d;
    E+=bd; it++;
    tabu[q]=(int)(it+tb+rnd(tr+1));
    if(E<bestE){
      bestE=E; lastImp=it;
      for(int i=1;i<=N;i++) bestA[i]=A(i);
      if(bestE<bestEglobal){
        bestEglobal=bestE;
        for(int i=1;i<=N;i++) bestAglobal[i]=bestA[i];
        saveBest(bestAglobal,bestEglobal,outfile);
      }
    }
    if(it-lastImp>noimp) break;
    if((it&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>=tend) break;
  }
  for(int i=1;i<=N;i++) A(i)=bestA[i];
  rebuild();
  return bestE;
}

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  double tlimit=atof(argv[2]);
  outfile=argv[3];
  int tb=argc>4?atoi(argv[4]):10;
  int tr=argc>5?atoi(argv[5]):10;
  long noimp=argc>6?atol(argv[6]):3000;
  int P=argc>7?atoi(argv[7]):30;
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<20;i++) xr();
  memset(abuf,0,sizeof abuf);

  bestEglobal=1000000000L;
  FILE*fin=fopen(outfile,"r");
  if(fin){
    char buf[4096]; int n=0;
    if(fgets(buf,sizeof buf,fin)){
      for(char*p=buf;*p;p++){ if(*p=='+') bestAglobal[++n]=1; else if(*p=='-') bestAglobal[++n]=-1; }
    }
    fclose(fin);
    if(n==N){ for(int i=1;i<=N;i++)A(i)=bestAglobal[i]; rebuild(); bestEglobal=E; }
  }

  static int pop[400][N+2];
  static long pe[400];
  if(P>400) P=400;
  clock_t t0=clock();
  double tstop=tlimit;

  /* init population */
  int haveSeed=(bestEglobal<1000000000L);
  for(int i=0;i<P;i++){
    if(haveSeed){ for(int j=1;j<=N;j++) A(j)=bestAglobal[j];
      int nf=(i*3)/2; for(int t=0;t<nf;t++){int q=1+rnd(N); A(q)=-A(q);} }
    else for(int j=1;j<=N;j++) A(j)=(rnd(2))?1:-1;
    rebuild();
    pe[i]=tabuImprove(noimp,tb,tr,tstop,t0);
    for(int j=1;j<=N;j++) pop[i][j]=A(j);
    if((double)(clock()-t0)/CLOCKS_PER_SEC>=tstop) break;
  }
  fprintf(stderr,"init done best=%ld t=%.1f\n",bestEglobal,(double)(clock()-t0)/CLOCKS_PER_SEC);

  long nchild=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tstop){
    /* tournament select two distinct parents */
    int a1=rnd(P),a2=rnd(P); int p1=(pe[a1]<pe[a2])?a1:a2;
    int b1=rnd(P),b2=rnd(P); int p2=(pe[b1]<pe[b2])?b1:b2;
    if(p2==p1) p2=rnd(P);
    /* uniform crossover */
    for(int j=1;j<=N;j++) A(j)= (rnd(2))?pop[p1][j]:pop[p2][j];
    rebuild();
    pe_child:;
    long ce=tabuImprove(noimp,tb,tr,tstop,t0);
    nchild++;
    /* replace worst */
    int worst=0; for(int i=1;i<P;i++) if(pe[i]>pe[worst]) worst=i;
    if(ce<=pe[worst]){
      pe[worst]=ce; for(int j=1;j<=N;j++) pop[worst][j]=A(j);
    } else if(rnd(100)<10){
      pe[worst]=ce; for(int j=1;j<=N;j++) pop[worst][j]=A(j);
    }
    if((nchild%200)==0){
      fprintf(stderr,"child=%ld best=%ld t=%.1f popworst=%ld\n",nchild,bestEglobal,(double)(clock()-t0)/CLOCKS_PER_SEC,pe[worst]);
    }
  }
  fprintf(stderr,"DONE best=%ld children=%ld\n",bestEglobal,nchild);
  printf("%ld\n",bestEglobal);
  return 0;
}

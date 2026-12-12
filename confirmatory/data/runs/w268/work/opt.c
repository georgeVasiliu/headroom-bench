#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define NMAX 700
static int N, MAXD;
static int Q[NMAX][NMAX];
static int Qd[NMAX];
static signed char xs[NMAX];
static long long g[NMAX];
static long long dl[NMAX];
static long long E;
static int tabu[NMAX];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}

static void buildQ(void){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i+1,b=j+1;int gg=gcdi(a,b);int L=a>b?a:b;int s=0;
    for(int d=1;d<=gg && d<=MAXD;d++) if(gg%d==0) s += N/d - L/d + 1;
    Q[i][j]=s;
  }
  for(int i=0;i<N;i++) Qd[i]=Q[i][i];
}
static void setx(const signed char *src){
  for(int i=0;i<N;i++) xs[i]=src[i];
  for(int i=0;i<N;i++){ long long s=0; const int *row=Q[i]; for(int j=0;j<N;j++) s+=(long long)row[j]*xs[j]; g[i]=s; }
  long long e=0; for(int i=0;i<N;i++) e+=(long long)xs[i]*g[i]; E=e;
  for(int i=0;i<N;i++) dl[i]=-4LL*xs[i]*(g[i]-(long long)Qd[i]*xs[i]);
}
static inline void doflip(int i){
  int xi=xs[i];
  E += dl[i];
  xs[i]=-xi;
  for(int j=0;j<N;j++){ g[j] -= 2*(long long)Q[j][i]*xi; }
  for(int j=0;j<N;j++) dl[j]=-4LL*xs[j]*(g[j]-(long long)Qd[j]*xs[j]);
}
static long long directE(void){
  long long e=0;
  for(int d=1;d<=N;d++){ if(d>MAXD) break; long long t=0; for(int i=d;i<=N;i+=d){t+=xs[i-1]; e+=t*t;} }
  return e;
}
static signed char bestx[NMAX];
static long long bestE;
static void savebest(const char *path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(xs[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int cmpdl(const void*a,const void*b){ long long x=*(const long long*)a,y=*(const long long*)b; return x<y?-1:(x>y); }

/* exhaustive for small N */
static long long exhaustive(void){
  long long best=1LL<<60;
  unsigned long long tot=1ULL<<N;
  for(unsigned long long m=0;m<tot;m++){
    for(int i=0;i<N;i++) xs[i] = ((m>>i)&1)?1:-1;
    long long e=0;
    for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=xs[i-1]; e+=t*t;} }
    if(e<best){best=e;memcpy(bestx,xs,N);}
  }
  return best;
}

int main(int argc,char**argv){
  N=atoi(argv[1]); MAXD=argc>2?atoi(argv[2]):N;
  double timebudget = argc>3?atof(argv[3]):10.0;
  const char *out = argc>4?argv[4]:"obest.txt";
  const char *seedf = argc>5?argv[5]:"-";
  int tenureLo = argc>6?atoi(argv[6]):8;
  int tenureHi = argc>7?atoi(argv[7]):18;
  long long stall = argc>8?atoll(argv[8]):300000;
  if(N>NMAX){printf("N too big\n");return 1;}
  buildQ();
  bestE = 1LL<<60;
  if(N<=24){ bestE=exhaustive(); setx(bestx); printf("EXH %d %lld\n",N,bestE); savebest(out); return 0; }
  signed char cur[NMAX];
  int haveSeed=0;
  if(strcmp(seedf,"-")!=0){ FILE*sf=fopen(seedf,"r"); if(sf){ int c,k=0; while((c=fgetc(sf))!=EOF && k<N){ if(c=='+'){cur[k++]=1;} else if(c=='-'){cur[k++]=-1;} } fclose(sf); if(k==N) haveSeed=1; } }
  double tstart=(double)clock()/CLOCKS_PER_SEC;
  int run=0; long long iter=0;
  while(1){
    if((double)clock()/CLOCKS_PER_SEC - tstart > timebudget) break;
    int mode = run%4;
    if(run==0 && haveSeed) setx(cur);
    else if(bestE<(1LL<<59) && mode==0){ memcpy(cur,bestx,N); for(int z=0;z<2+(int)(rnd()%6);z++){int i=(int)(rnd()%N);cur[i]=-cur[i];} setx(cur); }
    else if(bestE<(1LL<<59) && mode==1){ memcpy(cur,bestx,N); int k=N/10+(int)(rnd()%(unsigned)(N/3)); for(int z=0;z<k;z++){int i=(int)(rnd()%N);cur[i]=-cur[i];} setx(cur); }
    else { for(int i=0;i<N;i++) cur[i]=(rnd()&1)?1:-1; setx(cur); }
    for(int i=0;i<N;i++) tabu[i]=0;
    if(E<bestE){bestE=E;memcpy(bestx,xs,N);savebest(out);}
    long long lastImp=iter;
    for(;;){
      if((iter & 511)==0 && (double)clock()/CLOCKS_PER_SEC - tstart > timebudget) goto done;
      iter++;
      int bi=-1; long long bd=1LL<<60;
      for(int i=0;i<N;i++){
        long long d=dl[i];
        if(tabu[i]>iter){ if(E+d<bestE && d<bd){bd=d;bi=i;} }
        else if(d<bd){bd=d;bi=i;}
      }
      if(bi<0){ for(int i=0;i<N;i++) if(dl[i]<bd){bd=dl[i];bi=i;} }
      doflip(bi);
      tabu[bi]=iter+tenureLo+(int)(rnd()%(unsigned)(tenureHi-tenureLo+1));
      if(E<bestE){bestE=E;memcpy(bestx,xs,N);savebest(out);lastImp=iter;}
      if(iter-lastImp>stall) break;
    }
    run++;
  }
done:
  setx(bestx);
  fprintf(stderr,"N=%d MAXD=%d bestE=%lld directE=%lld iters=%lld runs=%d\n",N,MAXD,bestE,directE(),iter,run);
  return 0;
}

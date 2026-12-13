#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef N
#define N 178
#endif
#define M (2*N)
static int a[N], C[N], W[N], S[N], D[M];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int bestA[N]; static long long bestE=1LL<<60;
static void fullrecompute(){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
  for(int i=0;i<N;i++){W[i]=0;S[i]=0;}
  for(int k=1;k<N;k++){
    for(int i=0;i+k<N;i++) W[i]+=C[k]*a[i+k];
    for(int i=k;i<N;i++) W[i]+=C[k]*a[i-k];
    for(int i=k;i+k<N;i++) S[i]+=a[i-k]*a[i+k];
  }
  for(int s=0;s<M;s++){int v=0;for(int m=0;m<N;m++){int j=s-m;if(j>=0&&j<N)v+=a[m]*a[j];}D[s]=v;}
}
static int dC[N], dS[N], dW[N];
static inline long long dval(int i){ return -4LL*a[i]*W[i] + 4LL*(N-1) + 8LL*S[i]; }
static void flipInc(int p){
  int ap=a[p];
  for(int k=1;k<N;k++){int t=0;if(p+k<N)t+=a[p+k];if(p-k>=0)t+=a[p-k];int d=-2*ap*t;dC[k]=d;C[k]+=d;}
  for(int i=0;i<N;i++){
    int q=2*i-p; dS[i]=(i!=p&&q>=0&&q<N)? -2*ap*a[q] : 0;
    int m=i>p?i-p:p-i; int cm=(m==0)?N:C[m]-dC[m];
    int v=-2*ap*(cm+D[p+i]-2*ap*a[i]);
    if(i!=p) v+=-2*ap*cm-2*ap*dC[m];
    dW[i]=v;
  }
  for(int i=0;i<N;i++){S[i]+=dS[i];W[i]+=dW[i];}
  for(int s=0;s<M;s++){int q=s-p;if(s!=2*p&&q>=0&&q<N)D[s]+=-4*ap*a[q];}
  a[p]=-ap;
}
#ifdef TEST
static void dump(const char*tag){
  static int c0[N],w0[N],s0[N],d0[M];
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];c0[k]=c;}
  for(int i=0;i<N;i++){w0[i]=0;s0[i]=0;}
  for(int k=1;k<N;k++){for(int i=0;i+k<N;i++)w0[i]+=c0[k]*a[i+k];for(int i=k;i<N;i++)w0[i]+=c0[k]*a[i-k];for(int i=k;i+k<N;i++)s0[i]+=a[i-k]*a[i+k];}
  for(int s=0;s<M;s++){int v=0;for(int m=0;m<N;m++){int j=s-m;if(j>=0&&j<N)v+=a[m]*a[j];}d0[s]=v;}
  for(int k=1;k<N;k++) if(c0[k]!=C[k]){printf("%s C %d %d %d\n",tag,k,c0[k],C[k]);exit(1);}
  for(int i=0;i<N;i++){ if(w0[i]!=W[i]){printf("%s W %d %d %d\n",tag,i,w0[i],W[i]);exit(1);} if(s0[i]!=S[i]){printf("%s S %d %d %d\n",tag,i,s0[i],S[i]);exit(1);} }
  for(int s=0;s<M;s++) if(d0[s]!=D[s]){printf("%s D %d %d %d\n",tag,s,d0[s],D[s]);exit(1);}
  long long ee=0; for(int k=1;k<N;k++) ee+=(long long)c0[k]*c0[k];
  if(ee!=E){printf("%s E %lld %lld\n",tag,ee,E);exit(1);}
  for(int i=0;i<N;i++){ long long dd=0;int ai=a[i];
    for(int k=1;k<N;k++){int t=0;if(i+k<N)t+=a[i+k];if(i-k>=0)t+=a[i-k];int dk=-2*ai*t;dd+=2LL*C[k]*dk+(long long)dk*dk;}
    if(dd!=dval(i)){printf("%s dval %d %lld %lld\n",tag,i,dd,dval(i));exit(1);} }
}
#endif
static void writeBest(){
  FILE*f=fopen("best_all.txt","w");
  for(int i=0;i<N;i++)fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
  FILE*g=fopen("best_all_E.txt","w"); fprintf(g,"%lld\n",bestE); fclose(g);
}
static int tryReadBest(){
  FILE*f=fopen("best_all.txt","r");
  if(!f)return 0;
  int n=0,c;
  while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(n<N) a[n++]=(c=='+')?1:-1; } }
  fclose(f);
  if(n!=N)return 0;
  fullrecompute(); return 1;
}
int main(int argc,char**argv){
  double secs=atof(argv[1]); int seed=atoi(argv[2]);
  rs^=(unsigned long long)seed*2654435761ULL+12345;
  int have=tryReadBest();
  int TMIN=argc>3?atoi(argv[3]):2, TMAX=argc>4?atoi(argv[4]):8;
  if(have){bestE=E;memcpy(bestA,a,sizeof(a));}
  static long long tabu[N];
  clock_t t0=clock();
  int runs=0;
#ifdef TEST
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  fullrecompute(); dump("init");
  for(int t=0;t<3000;t++){ int p=(int)(xr()%N); long long d=dval(p); flipInc(p); E+=d; dump("s"); }
  printf("fused OK\n"); return 0;
#endif
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    runs++;
    int ten = TMIN + (int)(xr()%(unsigned)(TMAX-TMIN+1));
    long long patience = 5000 + (long long)(xr()%40000);
    if(runs%3==0 && have){ memcpy(a,bestA,sizeof(a)); fullrecompute();
      int k=4+(int)(xr()%30); for(int j=0;j<k;j++){int p=(int)(xr()%N);long long d=dval(p);flipInc(p);E+=d;} }
    else { for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1; fullrecompute(); }
    for(int i=0;i<N;i++)tabu[i]=0;
    long long lastImp=0; long long it=0;
    while(1){
      it++;
      long long bd=1LL<<60; int bi=-1;
      for(int i=0;i<N;i++){
        long long d=dval(i);
        if((tabu[i]<=it||E+d<bestE)&&d<bd){bd=d;bi=i;}
      }
      if(bi<0){bi=(int)(xr()%N); bd=dval(bi);}
      flipInc(bi); E+=bd;
      tabu[bi]=it+ten+(long long)(xr()%3);
      if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));lastImp=it;writeBest();}
      if(it-lastImp>patience) break;
      if((it&2047)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC >= secs) break;
    }
  }
  writeBest();
  printf("bestE=%lld runs=%d\n",bestE,runs);
  return 0;
}

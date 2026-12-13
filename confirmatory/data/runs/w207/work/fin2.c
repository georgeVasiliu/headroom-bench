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
static int dC[N], dD[M], dS[N], dW[N];
static inline long long dval(int i){ return -4LL*a[i]*W[i] + 4LL*(N-1) + 8LL*S[i]; }
static void flipInc(int p){
  int ap=a[p];
  for(int k=1;k<N;k++){int t=0;if(p+k<N)t+=a[p+k];if(p-k>=0)t+=a[p-k];dC[k]=-2*ap*t;}
  for(int s=0;s<M;s++){int q=s-p;if(s!=2*p&&q>=0&&q<N)dD[s]=-4*ap*a[q];else dD[s]=0;}
  for(int i=0;i<N;i++){int q=2*i-p;if(i!=p&&q>=0&&q<N)dS[i]=-2*ap*a[q];else dS[i]=0;}
  for(int i=0;i<N;i++){
    int m=i>p?i-p:p-i; int cm=(m==0)?N:C[m];
    int v=-2*ap*(cm+D[p+i]-2*ap*a[i]);
    if(i!=p) v+=-2*ap*cm-2*ap*dC[m];
    dW[i]=v;
  }
  for(int k=1;k<N;k++)C[k]+=dC[k];
  for(int s=0;s<M;s++)D[s]+=dD[s];
  for(int i=0;i<N;i++){S[i]+=dS[i];W[i]+=dW[i];}
  a[p]=-ap;
  E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];
}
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
  if(have){bestE=E;memcpy(bestA,a,sizeof(a));} 
  static long long tabu[N];
  clock_t t0=clock();
  int runs=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    runs++;
    int ten = 2 + (int)(xr()%7);
    long long patience = 5000 + (long long)(xr()%40000);
    if(runs%3==0 && have){ memcpy(a,bestA,sizeof(a)); fullrecompute();
      int k=4+(int)(xr()%25); for(int j=0;j<k;j++) flipInc((int)(xr()%N)); }
    else { for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1; fullrecompute(); }
    for(int i=0;i<N;i++)tabu[i]=0;
    long long lastImp=0; long long it=0;
    double tstart=(double)(clock()-t0)/CLOCKS_PER_SEC;
    while(1){
      it++;
      long long bd=1LL<<60; int bi=-1;
      for(int i=0;i<N;i++){
        long long d=dval(i);
        if((tabu[i]<=it||E+d<bestE)&&d<bd){bd=d;bi=i;}
      }
      if(bi<0)bi=(int)(xr()%N);
      flipInc(bi);
      tabu[bi]=it+ten+(long long)(xr()%3);
      if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));lastImp=it;writeBest();}
      if(it-lastImp>patience) break;
      if((it&1023)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC >= secs) break;
    }
    fprintf(stderr,"run %d ten=%d pat=%lld it=%lld bestE=%lld\n",runs,ten,patience,it,bestE);
  }
  if(argc>3 && atoi(argv[3])==1){
    memcpy(a,bestA,sizeof(a)); fullrecompute();
    int imp=1; int rounds=0;
    while(imp && rounds<200){ imp=0; rounds++;
      long long bd=0; int bi=-1,bj=-1;
      for(int i=0;i<N;i++){
        long long di=dval(i); flipInc(i);
        for(int j=0;j<N;j++) if(j!=i){ long long d=di+dval(j); if(d<bd){bd=d;bi=i;bj=j;} }
        flipInc(i);
      }
      if(bi>=0){ flipInc(bi); flipInc(bj); imp=1;
        int imp2=1; while(imp2){imp2=0; long long bb=0;int bk=-1;
          for(int i=0;i<N;i++){long long d=dval(i); if(d<bb){bb=d;bk=i;}}
          if(bk>=0){flipInc(bk);imp2=1;} }
        if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));writeBest();}
        fprintf(stderr,"2flip round %d E=%lld\n",rounds,E);
      }
    }
  }
  writeBest();
  printf("bestE=%lld runs=%d\n",bestE,runs);
  return 0;
}

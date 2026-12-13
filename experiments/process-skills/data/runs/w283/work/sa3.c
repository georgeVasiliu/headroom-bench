#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+2];
static int *A;                /* dense (N+2)*(N+2) */
static int64_t g[N+2], delta_[N+2];
static int64_t E, bestE;
static int bestx[N+2];
static int M[N+2];
static const char*OUT;
static uint64_t rs;
static inline uint64_t rnd64(void){uint64_t z=(rs+=0x9E3779B97F4A7C15ULL);z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL;z=(z^(z>>27))*0x94D049BB133111EBULL;return z^(z>>31);}
static inline double rndd(void){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static inline int rndi(int n){return (int)(rnd64()%(uint64_t)n);}
static int gcdi(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static double now(void){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static void save(void){FILE*f=fopen(OUT,"w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void note(void){ if(E<bestE){bestE=E;memcpy(bestx+1,x+1,sizeof(int)*N);save();} }
#define AI(i,j) A[(i)*(N+2)+(j)]
static void build(void){
  for(int d=1;d<=N;d++)M[d]=N/d;
  A=malloc(sizeof(int)*(N+2)*(N+2)); memset(A,0,sizeof(int)*(N+2)*(N+2));
  for(int i=1;i<=N;i++){
    for(int j=1;j<=N;j++){
      int gg=gcdi(i,j); int mx=i>j?i:j; int v=0;
      for(int d=1;d*d<=gg;d++) if(gg%d==0){ v+=M[d]-mx/d+1; int e=gg/d; if(e!=d) v+=M[e]-mx/e+1; }
      AI(i,j)=v;
    }
  }
}
static void initE(void){
  for(int i=1;i<=N;i++){ int64_t s=0; for(int j=1;j<=N;j++) s+=(int64_t)AI(i,j)*x[j]; g[i]=s; }
  E=0; for(int i=1;i<=N;i++) E+=x[i]*g[i];
  for(int i=1;i<=N;i++) delta_[i]=4*(int64_t)AI(i,i)-4*x[i]*g[i];
}
static int64_t directE(void){ int64_t e=0; for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(int64_t)t*t;}} return e; }
static inline void flip(int i){
  int old=x[i]; E+=delta_[i]; x[i]=-old;
  int64_t d2=-2*(int64_t)old;
  int*row=&AI(i,0);
  for(int j=1;j<=N;j++){ g[j]+=(int64_t)row[j]*d2; }
  for(int j=1;j<=N;j++){ delta_[j]=4*(int64_t)AI(j,j)-4*x[j]*g[j]; }
}
int main(int argc,char**argv){
  int mode=atoi(argv[1]); const char*inf=argv[2]; OUT=argv[3]; double TL=atof(argv[4]);
  double T0=argc>5?atof(argv[5]):3.0, T1=argc>6?atof(argv[6]):0.05;
  rs=argc>7?strtoull(argv[7],0,10):1234567890123ULL;
  build();
  FILE*f=fopen(inf,"r"); if(!f){fprintf(stderr,"no seed\n");return 1;} int c,k=0;
  while((c=fgetc(f))!=EOF&&k<N) if(c=='+'||c=='-') x[++k]=(c=='-')?-1:1;
  fclose(f); if(k!=N){fprintf(stderr,"seed len %d\n",k);return 1;}
  initE();
  int64_t dchk=directE();
  if(dchk!=E){fprintf(stderr,"MISMATCH %lld %lld\n",(long long)E,(long long)dchk);return 1;}
  bestE=E; memcpy(bestx+1,x+1,sizeof(int)*N); save();
  fprintf(stderr,"init E=%lld\n",(long long)E);
  double t0=now();
  if(mode==0){ /* SA */
    long long it=0,acc=0;
    while(now()-t0<TL){
      double frac=(now()-t0)/TL; double T=T0*pow(T1/T0,frac);
      double iT=1.0/T;
      for(int s=0;s<20000;s++){
        int i=1+rndi(N); int64_t dl=delta_[i];
        if(dl<=0||rndd()<exp(-(double)dl*iT)){ flip(i); acc++; if(E<bestE) note(); }
        it++;
      }
    }
    fprintf(stderr,"SA it=%lld acc=%lld E=%lld best=%lld\n",it,acc,(long long)E,(long long)bestE);
  } else if(mode==1){ /* tabu */
    static int tabu[N+2]; long long it=0; int tenure=10; double last=now();
    while(now()-t0<TL){
      int bi=-1; int64_t bd=INT64_MAX;
      for(int i=1;i<=N;i++){ if(tabu[i]>it) continue; if(delta_[i]<bd){bd=delta_[i];bi=i;} }
      if(bi<0){ for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;} }
      flip(bi); it++; tabu[bi]=it+tenure+rndi(5);
      if(E<bestE) note();
      if(now()-last>0.5){ memcpy(x+1,bestx+1,sizeof(int)*N); initE(); memset(tabu,0,sizeof(tabu)); tenure=6+rndi(12); last=now();
        int kk=3+rndi(6); for(int q=0;q<kk;q++) flip(1+rndi(N)); }
    }
    fprintf(stderr,"tabu it=%lld best=%lld\n",it,(long long)bestE);
  } else if(mode==6){ /* ILS2 + randomized 3-flip intensification */
    static int curx[N+2]; memcpy(curx+1,x+1,sizeof(int)*N); int64_t curE=E;
    long long it=0,acc=0; int stuck=0; static int sub[700]; for(int t=0;t<N;t++) sub[t]=t+1;
    while(now()-t0<TL){
      for(;;){
        while(1){ int bi=-1; int64_t bd=0;
          for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;}
          if(bi<0) break; flip(bi); }
        int bi=-1,bj=-1; int64_t bd=0;
        for(int i=1;i<=N;i++){ int64_t di=delta_[i]; int xi=x[i]; int*row=&AI(i,0);
          for(int j=i+1;j<=N;j++){ int64_t v=di+delta_[j]+8*(int64_t)row[j]*xi*x[j]; if(v<bd){bd=v;bi=i;bj=j;} } }
        if(bi>=0){ flip(bi); flip(bj); continue; }
        /* 3-flip on random subset */
        int K=60+rndi(50); if(K>N)K=N;
        for(int t=0;t<K;t++){ int p=t+rndi(N-t); int tmp=sub[t]; sub[t]=sub[p]; sub[p]=tmp; }
        int b1=-1,b2=-1,b3=-1; int64_t bv=0;
        for(int a1=0;a1<K;a1++){ int i=sub[a1]; int64_t di=delta_[i]; int xi=x[i]; int*ri=&AI(i,0);
          for(int a2=a1+1;a2<K;a2++){ int j=sub[a2]; int64_t v2=di+delta_[j]+8*(int64_t)ri[j]*xi*x[j]; if(v2>=bv) continue; int xj=x[j]; int*rj=&AI(j,0);
            for(int a3=a2+1;a3<K;a3++){ int k3=sub[a3];
              int64_t v=v2+delta_[k3]+8*((int64_t)ri[k3]*xi*x[k3]+(int64_t)rj[k3]*xj*x[k3]);
              if(v<bv){bv=v;b1=i;b2=j;b3=k3;} } } }
        if(b1<0) break;
        flip(b1); flip(b2); flip(b3);
      }
      it++;
      if(E<bestE){ note(); acc++; }
      double thr=T0*(1.0-0.5*(now()-t0)/TL);
      if((double)E<=(double)curE+thr){ memcpy(curx+1,x+1,sizeof(int)*N); curE=E; stuck=0; }
      else { stuck++; memcpy(x+1,curx+1,sizeof(int)*N); initE(); }
      int kk;
      if(stuck>100 && rndd()<0.03){ memcpy(x+1,bestx+1,sizeof(int)*N); initE(); kk=15+rndi(30); stuck=0; }
      else kk=2+rndi(4+(stuck>40?10:0));
      for(int q=0;q<kk;q++) flip(1+rndi(N));
    }
    fprintf(stderr,"ILS3 it=%lld acc=%lld curE=%lld best=%lld\n",it,acc,(long long)curE,(long long)bestE);
  } else if(mode==5){ /* memetic: population of deep local optima + crossover */
    #define P 16
    static int pop[P][N+2]; static int64_t popE[P];
    int npop=0;
    for(int q=0;q<P;q++){
      if(q>0){ int kk=8+rndi(40); for(int t=0;t<kk;t++) flip(1+rndi(N)); }
      for(;;){
        while(1){ int bi=-1; int64_t bd=0;
          for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;}
          if(bi<0) break; flip(bi); }
        int bi=-1,bj=-1; int64_t bd=0;
        for(int i=1;i<=N;i++){ int64_t di=delta_[i]; int xi=x[i]; int*row=&AI(i,0);
          for(int j=i+1;j<=N;j++){ int64_t v=di+delta_[j]+8*(int64_t)row[j]*xi*x[j]; if(v<bd){bd=v;bi=i;bj=j;} } }
        if(bi<0) break; flip(bi); flip(bj);
      }
      memcpy(pop[q]+1,x+1,sizeof(int)*N); popE[q]=E; npop++; if(E<bestE) note();
      if(q==0){ memcpy(x+1,bestx+1,sizeof(int)*N); initE(); }
    }
    long long it=0;
    while(now()-t0<TL){
      /* tournament selection */
      int a=rndi(P),b=rndi(P),c=rndi(P); if(popE[b]<popE[a])a=b; if(popE[c]<popE[a])a=c;
      int d2=rndi(P),e2=rndi(P); if(popE[e2]<popE[d2])d2=e2; if(d2==a) d2=(a+1)%P;
      int m=rndi(P); if(popE[m]>popE[a]) { /* replace worst-ish: choose worst */ }
      /* child = uniform crossover */
      for(int i=1;i<=N;i++) x[i]= (rnd64()&1)? pop[a][i] : pop[d2][i];
      initE();
      for(;;){
        while(1){ int bi=-1; int64_t bd=0;
          for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;}
          if(bi<0) break; flip(bi); }
        int bi=-1,bj=-1; int64_t bd=0;
        for(int i=1;i<=N;i++){ int64_t di=delta_[i]; int xi=x[i]; int*row=&AI(i,0);
          for(int j=i+1;j<=N;j++){ int64_t v=di+delta_[j]+8*(int64_t)row[j]*xi*x[j]; if(v<bd){bd=v;bi=i;bj=j;} } }
        if(bi<0) break; flip(bi); flip(bj);
      }
      it++;
      if(E<bestE) note();
      /* find worst */
      int w=0; for(int q=1;q<P;q++) if(popE[q]>popE[w]) w=q;
      if(E<popE[w]){ memcpy(pop[w]+1,x+1,sizeof(int)*N); popE[w]=E; }
      else if(rndd()<0.15){ /* random immigrant descent */ memcpy(x+1,bestx+1,sizeof(int)*N); initE();
        int kk=10+rndi(40); for(int t=0;t<kk;t++) flip(1+rndi(N));
        for(;;){ while(1){ int bi=-1; int64_t bd=0;
            for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;}
            if(bi<0) break; flip(bi); }
          int bi=-1,bj=-1; int64_t bd=0;
          for(int i=1;i<=N;i++){ int64_t di=delta_[i]; int xi=x[i]; int*row=&AI(i,0);
            for(int j=i+1;j<=N;j++){ int64_t v=di+delta_[j]+8*(int64_t)row[j]*xi*x[j]; if(v<bd){bd=v;bi=i;bj=j;} } }
          if(bi<0) break; flip(bi); flip(bj); }
        if(E<bestE) note();
        int w2=0; for(int q=1;q<P;q++) if(popE[q]>popE[w2]) w2=q;
        if(E<popE[w2]){ memcpy(pop[w2]+1,x+1,sizeof(int)*N); popE[w2]=E; }
      }
    }
    fprintf(stderr,"memetic it=%lld best=%lld\n",it,(long long)bestE);
  } else if(mode==4){ /* ILS with 1-flip descent + 2-flip intensification */
    static int curx[N+2]; memcpy(curx+1,x+1,sizeof(int)*N); int64_t curE=E;
    long long it=0,acc=0; int stuck=0;
    while(now()-t0<TL){
      for(;;){
        /* 1-flip descent */
        while(1){ int bi=-1; int64_t bd=0;
          for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;}
          if(bi<0) break; flip(bi); }
        /* 2-flip scan */
        int bi=-1,bj=-1; int64_t bd=0;
        for(int i=1;i<=N;i++){ int64_t di=delta_[i]; int xi=x[i]; int*row=&AI(i,0);
          for(int j=i+1;j<=N;j++){ int64_t v=di+delta_[j]+8*(int64_t)row[j]*xi*x[j]; if(v<bd){bd=v;bi=i;bj=j;} } }
        if(bi<0) break;
        flip(bi); flip(bj);
      }
      it++;
      if(E<bestE){ note(); acc++; }
      if(E<=curE){ memcpy(curx+1,x+1,sizeof(int)*N); curE=E; stuck=0; }
      else { stuck++; memcpy(x+1,curx+1,sizeof(int)*N); initE(); }
      int kk;
      if(stuck>100 && rndd()<0.03){ memcpy(x+1,bestx+1,sizeof(int)*N); initE(); kk=15+rndi(30); stuck=0; }
      else kk=2+rndi(4+(stuck>40?10:0));
      for(int q=0;q<kk;q++) flip(1+rndi(N));
    }
    fprintf(stderr,"ILS2 it=%lld acc=%lld best=%lld\n",it,acc,(long long)bestE);
  } else { /* ILS: best-improvement descend + kick, random walk on local optima */
    static int curx[N+2]; memcpy(curx+1,x+1,sizeof(int)*N); int64_t curE=E;
    long long it=0,acc=0; int stuck=0; int kickbase=(mode==3)?2:2;
    while(now()-t0<TL){
      /* best-improvement descent */
      while(1){ int bi=-1; int64_t bd=0;
        for(int i=1;i<=N;i++) if(delta_[i]<bd){bd=delta_[i];bi=i;}
        if(bi<0) break; flip(bi); }
      it++;
      if(E<bestE){ note(); acc++; }
      if(E<=curE){ memcpy(curx+1,x+1,sizeof(int)*N); curE=E; stuck=0; }
      else { stuck++; memcpy(x+1,curx+1,sizeof(int)*N); initE(); }
      int kk;
      if(stuck>200 && rndd()<0.05){ memcpy(x+1,bestx+1,sizeof(int)*N); initE(); kk=10+rndi(20); stuck=0; }
      else kk=kickbase+rndi(4+ (stuck>50?12:0));
      for(int q=0;q<kk;q++) flip(1+rndi(N));
    }
    fprintf(stderr,"ILS it=%lld acc=%lld best=%lld\n",it,acc,(long long)bestE);
  }
  memcpy(x+1,bestx+1,sizeof(int)*N);
  fprintf(stderr,"final direct E=%lld\n",(long long)directE());
  return 0;
}

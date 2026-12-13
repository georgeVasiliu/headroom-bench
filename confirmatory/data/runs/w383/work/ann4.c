#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#ifndef NN
#define NN 20
#endif
#define N NN

static unsigned char L[N][N], pos[N][N];
static unsigned char pc[N][N];
static long total;
static unsigned char bestL[N][N];
static long best_total = -1;
static const char *outfile = "best.txt";
static uint64_t rs = 88172645463325252ULL;
static long nacc=0, ntry=0;

static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(uint64_t)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static void build_pos(int r){ for(int c=0;c<N;c++) pos[r][L[r][c]]=c; }

static inline int pcnt(int a,int b){
  const unsigned char *La=L[a], *pb=pos[b];
  unsigned char tau[N];
  for(int c=0;c<N;c++) tau[c]=pb[La[c]];
  int cnt=0;
  for(int c=0;c<N;c++){ int t=tau[c]; cnt += (t>c) & (tau[t]==c); }
  return cnt;
}

static void recompute(void){
  total=0;
  for(int a=0;a<N;a++) build_pos(a);
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
    int v=pcnt(a,b); pc[a][b]=v; pc[b][a]=v; total+=v;
  }
}

static void save_best(void){
  FILE*f=fopen(outfile,"w");
  if(!f) return;
  for(int r=0;r<N;r++)
    for(int c=0;c<N;c++) fprintf(f,"%d%c",(int)bestL[r][c], c==N-1?'\n':' ');
  fclose(f);
}

#if NN==20
static void init_Z(int n){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%n; }
static void init_Z2Z10(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=((i+j)%2)*10 + (((i/2+j/2)%10)); }
static void init_Z22Z5(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i%4,b=j%4; int s=a^b; int k=((i/4)+(j/4))%5; L[i][j]=s*5+k; } }
static void init_D10(void){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int i1=r/2,j1=r%2,i2=c/2,j2=c%2;
    int i=(i1 + (j1? (10-i2)%10 : i2))%10;
    int j=(j1+j2)%2;
    L[r][c]=2*i+j; } }
static void init_F20(void){
  static const int p2[4]={1,2,4,3};
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int i1=r/4,j1=r%4,i2=c/4,j2=c%4;
    int i=(i1 + i2*p2[j1])%5; int j=(j1+j2)%4;
    L[r][c]=4*i+j; } }
#endif

static void read_L(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);} 
  int v;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){ if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"bad file\n");exit(1);} L[r][c]=(unsigned char)v; }
  fclose(f);
}

static void init_random(void){
  for(int r=0;r<N;r++)for(int c=0;c<N;c++) L[r][c]=(r+c)%N;
  for(int a=0;a<N;a++) build_pos(a);
  int steps = 100*N*N;
  for(int s=0;s<steps;s++){
    int a=rndi(N), b=rndi(N); if(a==b) continue;
    int tau[N]; for(int c=0;c<N;c++) tau[c]=pos[b][L[a][c]];
    int st=rndi(N), c=st; int cnt=0; int cols[N];
    do{ cols[cnt++]=c; c=tau[c]; } while(c!=st && cnt<N);
    for(int k=0;k<cnt;k++){ int cc=cols[k]; int t=L[a][cc]; L[a][cc]=L[b][cc]; L[b][cc]=(unsigned char)t; }
    build_pos(a); build_pos(b);
  }
}

/* annealing with given temperature range over iters; returns nothing, tracks best */
static void anneal(long iters,double T0,double T1){
  double T=T0;
  double ratio=pow(T1/T0,1.0/(double)iters);
  for(long it=0;it<iters;it++){
    T*=ratio;
    int a=rndi(N), b=rndi(N);
    if(a==b) continue;
    ntry++;
    int tau[N];
    for(int c=0;c<N;c++) tau[c]=pos[b][L[a][c]];
    int cols[N], ncols=0;
    int mode=rndi(100);
    unsigned char used[N]; memset(used,0,sizeof used);
    if(mode<55){
      int s=rndi(N), c=s;
      do { cols[ncols++]=c; c=tau[c]; } while(c!=s && ncols<N);
    } else if(mode<90){
      int ncyc=2+rndi(3);
      for(int k=0;k<ncyc;k++){
        int s=rndi(N);
        if(used[s]) continue;
        int c=s;
        do { used[c]=1; cols[ncols++]=c; c=tau[c]; } while(c!=s && ncols<N);
      }
    } else {
      int s=rndi(N); int c=s;
      do { used[c]=1; c=tau[c]; } while(c!=s);
      for(int x=0;x<N;x++) if(!used[x]) cols[ncols++]=x;
    }
    if(ncols<2||ncols>=N) continue;

    long old=0;
    { const unsigned char *pca=pc[a], *pcb=pc[b];
      for(int x=0;x<N;x++){ if(x!=a) old+=pca[x]; if(x!=b) old+=pcb[x]; }
      old-=pca[b]; }

    for(int k=0;k<ncols;k++){ int c=cols[k]; unsigned char t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
    build_pos(a); build_pos(b);

    int na[N], nb[N], nab; long nw=0;
    for(int x=0;x<N;x++){ if(x!=a){na[x]=pcnt(a,x); nw+=na[x];} if(x!=b){nb[x]=pcnt(b,x); nw+=nb[x];} }
    nab=pcnt(a,b); nw-=nab;
    long delta=nw-old;

    int acc = delta>=0;
    if(!acc){ double z=(double)delta/T; if(z>-12.0) acc = rndd()<exp(z); }
    if(acc){
      nacc++;
      for(int x=0;x<N;x++){ if(x!=a){pc[a][x]=pc[x][a]=(unsigned char)na[x];} if(x!=b){pc[b][x]=pc[x][b]=(unsigned char)nb[x];} }
      pc[a][b]=pc[b][a]=(unsigned char)nab;
      total+=delta;
      if(total>best_total){ best_total=total; memcpy(bestL,L,sizeof L); save_best(); }
    } else {
      for(int k=0;k<ncols;k++){ int c=cols[k]; unsigned char t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
      build_pos(a); build_pos(b);
    }
  }
}

int main(int argc,char**argv){
  const char *mode = argc>1?argv[1]:"groups";
#if NN==20
  if(!strcmp(mode,"groups")){
    init_Z(20); recompute(); printf("Z20        %ld\n",total);
    init_Z2Z10(); recompute(); printf("Z2xZ10     %ld\n",total);
    init_Z22Z5(); recompute(); printf("Z2xZ2xZ5   %ld\n",total);
    init_D10(); recompute(); printf("D10        %ld\n",total);
    init_F20(); recompute(); printf("F20        %ld\n",total);
    return 0;
  }
#endif
  if(!strcmp(mode,"anneal")){
    rs ^= (uint64_t)strtoull(argv[2],0,10)*2654435761ULL + 12345;
    double secs=atof(argv[3]);
    const char *init=argv[4];
    if(!strcmp(init,"random")) init_random();
#if NN==20
    else if(!strcmp(init,"D10")) init_D10();
    else if(!strcmp(init,"F20")) init_F20();
    else if(!strcmp(init,"Z22Z5")) init_Z22Z5();
    else if(!strcmp(init,"Z2Z10")) init_Z2Z10();
#endif
    else read_L(init);
    double T0 = argc>5?atof(argv[5]):3.0;
    double T1 = argc>6?atof(argv[6]):0.05;
    if(argc>7) outfile=argv[7];
    recompute();
    best_total=total; memcpy(bestL,L,sizeof L); save_best();
    clock_t t0=clock();
    long chunk=50000; long tot=0;
    while(1){
      anneal(chunk,T0,T1);
      tot+=chunk;
      if((double)(clock()-t0)/CLOCKS_PER_SEC > secs) break;
    }
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    fprintf(stderr,"iters %ld time %.2f rate %.3g/s acc %.3f BEST %ld\n",tot,el,tot/el,(double)nacc/ntry,best_total);
    printf("%ld\n",best_total);
    return 0;
  }
  if(!strcmp(mode,"score")){
    read_L(argv[2]); recompute(); printf("%ld\n",total); return 0;
  }
  return 0;
}

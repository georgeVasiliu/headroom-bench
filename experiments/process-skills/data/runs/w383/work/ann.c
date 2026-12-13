#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <time.h>

#define N 20

static int L[N][N], pos[N][N], pc[N][N];
static long total;
static int bestL[N][N];
static long best_total = -1;
static const char *outfile = "best.txt";
static uint64_t rs = 88172645463325252ULL;

static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd64()%(uint64_t)n); }
static inline double rndd(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static void build_pos(int r){ for(int c=0;c<N;c++) pos[r][L[r][c]]=c; }

static inline int pcnt(int a,int b){
  const int *La=L[a], *pb=pos[b];
  int cnt=0;
  for(int c=0;c<N;c++){
    int c2 = pb[La[c]];
    if(c2>c && pb[La[c2]]==c) cnt++;
  }
  return cnt;
}

static void recompute(void){
  total=0;
  for(int a=0;a<N;a++){ build_pos(a); }
  for(int a=0;a<N;a++)for(int b=a+1;b<N;b++){
    int v=pcnt(a,b); pc[a][b]=v; pc[b][a]=v; total+=v;
  }
}

static void save_best(void){
  FILE*f=fopen(outfile,"w");
  if(!f) return;
  for(int r=0;r<N;r++){
    for(int c=0;c<N;c++) fprintf(f,"%d%c",bestL[r][c], c==N-1?'\n':' ');
  }
  fclose(f);
}

/* ---------- group tables ---------- */
static void init_Z(int n){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=(i+j)%n; }
static void init_Z2Z10(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++) L[i][j]=((i+j)%2)*10 + (((i/2+j/2)%10)); }
static void init_Z22Z5(void){ for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i%4,b=j%4; int s=a^b; int k=((i/4)+(j/4))%5; L[i][j]=s*5+k; } }
static void init_D10(void){ /* elements: idx=2*i+j , i in Z10, j in Z2 ; (i1,j1)*(i2,j2)=(i1+(-1)^{j1} i2, j1+j2) */
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int i1=r/2,j1=r%2,i2=c/2,j2=c%2;
    int i=(i1 + (j1? (10-i2)%10 : i2))%10;
    int j=(j1+j2)%2;
    L[r][c]=2*i+j; } }
static void init_F20(void){ /* idx=4*i+j, i in Z5, j in Z4; b a = a^2 b ; (i1,j1)*(i2,j2)=(i1 + i2*2^{j1}, j1+j2) */
  static const int p2[4]={1,2,4,3};
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){
    int i1=r/4,j1=r%4,i2=c/4,j2=c%4;
    int i=(i1 + i2*p2[j1])%5; int j=(j1+j2)%4;
    L[r][c]=4*i+j; } }

static void read_L(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f){fprintf(stderr,"cannot open %s\n",fn);exit(1);} 
  for(int r=0;r<N;r++)for(int c=0;c<N;c++){ if(fscanf(f,"%d",&L[r][c])!=1){fprintf(stderr,"bad file\n");exit(1);} }
  fclose(f);
}

static void anneal(long iters,double T0,double T1){
  for(long it=0;it<iters;it++){
    double T = T0*pow(T1/T0,(double)it/(double)iters);
    int a=rndi(N), b=rndi(N);
    if(a==b) continue;
    int tau[N];
    for(int c=0;c<N;c++) tau[c]=pos[b][L[a][c]];
    int cols[N], ncols=0;
    int mode=rndi(100);
    char used[N]; memset(used,0,sizeof used);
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
      /* all but one random cycle */
      int s=rndi(N); int c=s;
      do { used[c]=1; c=tau[c]; } while(c!=s);
      for(int x=0;x<N;x++) if(!used[x]) cols[ncols++]=x;
    }
    if(ncols<2||ncols>=N) continue;

    long old=0;
    for(int x=0;x<N;x++){ if(x!=a) old+=pc[a][x]; if(x!=b) old+=pc[b][x]; }
    old-=pc[a][b];

    for(int k=0;k<ncols;k++){ int c=cols[k]; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
    build_pos(a); build_pos(b);

    int na[N], nb[N], nab; long nw=0;
    for(int x=0;x<N;x++){ if(x!=a){na[x]=pcnt(a,x); nw+=na[x];} if(x!=b){nb[x]=pcnt(b,x); nw+=nb[x];} }
    nab=pcnt(a,b); nw-=nab;
    long delta=nw-old;

    if(delta>=0 || rndd()<exp((double)delta/T)){
      for(int x=0;x<N;x++){ if(x!=a){pc[a][x]=na[x];pc[x][a]=na[x];} if(x!=b){pc[b][x]=nb[x];pc[x][b]=nb[x];} }
      pc[a][b]=nab; pc[b][a]=nab;
      total+=delta;
      if(total>best_total){ best_total=total; memcpy(bestL,L,sizeof L); save_best();
        fprintf(stderr,"[it %ld T %.3f] total %ld\n",it,T,total); }
    } else {
      for(int k=0;k<ncols;k++){ int c=cols[k]; int t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; }
      build_pos(a); build_pos(b);
    }
  }
}

int main(int argc,char**argv){
  /* argv: mode [args] */
  const char *mode = argc>1?argv[1]:"groups";
  if(!strcmp(mode,"groups")){
    init_Z(20); recompute(); printf("Z20        %ld\n",total);
    init_Z2Z10(); recompute(); printf("Z2xZ10     %ld\n",total);
    init_Z22Z5(); recompute(); printf("Z2xZ2xZ5   %ld\n",total);
    init_D10(); recompute(); printf("D10        %ld\n",total);
    init_F20(); recompute(); printf("F20        %ld\n",total);
    return 0;
  }
  if(!strcmp(mode,"anneal")){
    /* anneal seed secs init(T0 T1) */
    rs ^= (uint64_t)strtoull(argv[2],0,10)*2654435761ULL + 12345;
    double secs=atof(argv[3]);
    const char *init=argv[4];
    if(!strcmp(init,"D10")) init_D10();
    else if(!strcmp(init,"F20")) init_F20();
    else if(!strcmp(init,"Z22Z5")) init_Z22Z5();
    else if(!strcmp(init,"Z2Z10")) init_Z2Z10();
    else read_L(init);
    double T0 = argc>5?atof(argv[5]):3.0;
    double T1 = argc>6?atof(argv[6]):0.05;
    if(argc>7) outfile=argv[7];
    recompute();
    fprintf(stderr,"init total %ld\n",total);
    best_total=total; memcpy(bestL,L,sizeof L); save_best();
    clock_t t0=clock();
    long chunk=2000000;
    while(1){
      anneal(chunk,T0,T1);
      if((double)(clock()-t0)/CLOCKS_PER_SEC > secs) break;
    }
    fprintf(stderr,"BEST %ld\n",best_total);
    printf("%ld\n",best_total);
    return 0;
  }
  return 0;
}

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAXN 24
int n;
int L[MAXN][MAXN], posr[MAXN][MAXN], rowpos[MAXN][MAXN];
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m); }
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static void setcell(int r,int c,int v){
  int old=L[r][c];
  if(old>=0){ posr[r][old]=-1; rowpos[c][old]=-1; }
  L[r][c]=v; posr[r][v]=c; rowpos[c][v]=r;
}
static void clearall(void){
  for(int i=0;i<MAXN;i++) for(int j=0;j<MAXN;j++){ L[i][j]=-1; posr[i][j]=-1; rowpos[i][j]=-1; }
}
static long cnt_all(void){
  long t=0;
  for(int r1=0;r1<n;r1++) for(int r2=r1+1;r2<n;r2++){
    int c=0;
    for(int s=0;s<n;s++){
      int c1=posr[r1][s], c2=posr[r2][s];
      if(L[r2][c1]==L[r1][c2]) c++;
    }
    t += c>>1;
  }
  return t;
}
static int cyc[MAXN];
static int lastk,lasttype,lasta,lastb;
static int lastcyc[MAXN];
static int cR[2*MAXN],cC[2*MAXN],cV[2*MAXN],nC;
static void doswap(int type,int a,int b){
  nC=0;
  for(int i=0;i<lastk;i++){
    int r1,c1,r2,c2;
    if(type==0){ int c=lastcyc[i]; r1=a;c1=c;r2=b;c2=c; }
    else if(type==1){ int r=lastcyc[i]; r1=r;c1=a;r2=r;c2=b; }
    else { int c=lastcyc[i]; r1=rowpos[c][a]; r2=rowpos[c][b]; c1=c; c2=c; }
    cR[nC]=r1; cC[nC]=c1; cV[nC]=L[r1][c1]; nC++;
    cR[nC]=r2; cC[nC]=c2; cV[nC]=L[r2][c2]; nC++;
  }
  for(int i=0;i<nC;i++){ posr[cR[i]][cV[i]]=-1; rowpos[cC[i]][cV[i]]=-1; }
  for(int i=0;i<nC;i+=2){
    int r1=cR[i],c1=cC[i],r2=cR[i+1],c2=cC[i+1];
    int u=cV[i],v=cV[i+1];
    L[r1][c1]=v; posr[r1][v]=c1; rowpos[c1][v]=r1;
    L[r2][c2]=u; posr[r2][u]=c2; rowpos[c2][u]=r2;
  }
}
static void apply_move(int type,int a,int b,int c0){
  int k=0,x=c0;
  if(type==0){ do{ cyc[k++]=x; x=posr[b][L[a][x]]; }while(x!=c0 && k<MAXN); }
  else if(type==1){ do{ cyc[k++]=x; x=rowpos[b][L[x][a]]; }while(x!=c0 && k<MAXN); }
  else { do{ cyc[k++]=x; x=posr[rowpos[x][a]][b]; }while(x!=c0 && k<MAXN); }
  for(int i=0;i<k;i++) lastcyc[i]=cyc[i];
  lastk=k; lasttype=type; lasta=a; lastb=b;
  doswap(type,a,b);
}
static void undo_move(void){ doswap(lasttype,lasta,lastb); }
static void read_sq(const char*path){
  FILE*f=fopen(path,"r"); if(!f){fprintf(stderr,"cannot open %s\n",path);exit(1);}
  clearall();
  for(int r=0;r<n;r++) for(int c=0;c<n;c++){ int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"short file\n");exit(1);} setcell(r,c,v);} 
  fclose(f);
}
static void write_sq(const char*path){
  FILE*f=fopen(path,"w");
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c) fprintf(f," "); fprintf(f,"%d",L[r][c]); } fprintf(f,"\n"); }
  fclose(f);
}
static void init_cyclic(void){ clearall(); for(int r=0;r<n;r++) for(int c=0;c<n;c++) setcell(r,c,(r+c)%n); }
/* dihedral group of order 2m acting on Z_m; elements 0..m-1 = rot_i, m..2m-1 = ref_i */
static void init_dihedral(void){
  int m=n/2; clearall();
  int (*mul)[2]=(int(*)[2])malloc(sizeof(int)*n*n*2); /* store as index: type,i */
  (void)mul;
  /* element e: idx<m -> rot_{idx}; idx>=m -> ref_{idx-m} */
  /* rot_i*rot_j=rot_{i+j}; rot_i*ref_j=ref_{i+j}; ref_i*rot_j=ref_{i-j}; ref_i*ref_j=rot_{i-j} */
  for(int a=0;a<n;a++) for(int b=0;b<n;b++){
    int ia=a%m, ja=b%m, ta=a/m, tb=b/m, r,idx;
    if(ta==0&&tb==0){ idx=(ia+ja)%m; }
    else if(ta==0&&tb==1){ idx=m+((ia+ja)%m); }
    else if(ta==1&&tb==0){ idx=m+((ia-ja)%m+m)%m; }
    else { idx=((ia-ja)%m+m)%m; }
    setcell(a,b,idx);
  }
}
static void randomize(int steps){
  for(int i=0;i<steps;i++){
    int type=rndint(3);
    if(type==0){ int a=rndint(n),b=rndint(n); if(a==b) continue; apply_move(0,a,b,rndint(n)); }
    else if(type==1){ int a=rndint(n),b=rndint(n); if(a==b) continue; apply_move(1,a,b,rndint(n)); }
    else { int a=rndint(n),b=rndint(n); if(a==b) continue; apply_move(2,a,b,rndint(n)); }
  }
}
int main(int argc,char**argv){
  const char*mode="count"; int seed=12345; double secs=5.0, t0=2.0, t1=0.35;
  const char*in=NULL; const char*out="best.txt"; const char*start="dihedral";
  for(int i=1;i<argc;i++){
    if(!strcmp(argv[i],"-mode")) mode=argv[++i];
    else if(!strcmp(argv[i],"-n")) n=atoi(argv[++i]);
    else if(!strcmp(argv[i],"-seed")) seed=atoi(argv[++i]);
    else if(!strcmp(argv[i],"-secs")) secs=atof(argv[++i]);
    else if(!strcmp(argv[i],"-in")) in=argv[++i];
    else if(!strcmp(argv[i],"-out")) out=argv[++i];
    else if(!strcmp(argv[i],"-start")) start=argv[++i];
    else if(!strcmp(argv[i],"-t0")) t0=atof(argv[++i]);
    else if(!strcmp(argv[i],"-t1")) t1=atof(argv[++i]);
  }
  rs=(unsigned long long)seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=88172645463325252ULL;
  for(int i=0;i<20;i++) rnd64();
  if(!strcmp(mode,"count")){ if(!in){fprintf(stderr,"need -in\n");return 1;} read_sq(in); printf("%ld\n",cnt_all()); return 0; }
  if(!strcmp(mode,"init")){ if(!strcmp(start,"dihedral")) init_dihedral(); else init_cyclic(); write_sq(out); printf("%ld\n",cnt_all()); return 0; }
  if(!strcmp(mode,"lift")){ /* read k=n/2 square, write n-square product with Z2 */
    int k=n/2; int A[24][24]; FILE*f=fopen(in,"r"); if(!f){fprintf(stderr,"no in\n");return 1;}
    for(int r=0;r<k;r++) for(int c=0;c<k;c++) if(fscanf(f,"%d",&A[r][c])!=1){fprintf(stderr,"short\n");return 1;} fclose(f);
    clearall();
    for(int i=0;i<2;i++) for(int r=0;r<k;r++) for(int j=0;j<2;j++) for(int c=0;c<k;c++)
      setcell(i*k+r, j*k+c, ((i+j)%2)*k + A[r][c]);
    write_sq(out); printf("%ld\n",cnt_all()); return 0;
  }
  /* SA / hill climb */
  if(in) read_sq(in);
  else if(!strcmp(start,"dihedral")) init_dihedral();
  else if(!strcmp(start,"cyclic")) init_cyclic();
  else if(!strcmp(start,"random")){ init_cyclic(); randomize(3000); }
  long cur=cnt_all(), best=cur;
  write_sq(out);
  clock_t tstart=clock(); double elapsed=0;
  long iters=0;
  int maxn=n;
  while(1){
    double frac;
    /* round based on total time: cycles of cooling */
    elapsed=(double)(clock()-tstart)/CLOCKS_PER_SEC;
    if(elapsed>secs) break;
    frac = elapsed/secs;
    double T = t0*pow(t1/t0, frac);
    for(int inner=0; inner<2000; inner++){
      int type=rndint(3);
      int a=rndint(maxn),b=rndint(maxn); if(a==b) continue;
      int c0=rndint(maxn);
      apply_move(type,a,b,c0);
      long nc=cnt_all();
      iters++;
      if(nc>=cur){ cur=nc; }
      else if(rnd01()<exp((double)(nc-cur)/T)){ cur=nc; }
      else { undo_move(); }
      if(cur>best){ best=cur; write_sq(out); }
    }
  }
  printf("best %ld iters %ld\n",best,iters);
  write_sq(out);
  return 0;
}

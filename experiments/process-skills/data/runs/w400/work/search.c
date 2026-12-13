#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20
static int L[N][N];
static int TT[N][N]; /* t[r][s] for r<s */
static long total;
static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }

static int paircount(int r1,int r2){
  int pi[N];
  for(int c=0;c<N;c++) pi[L[r1][c]]=L[r2][c];
  int cnt=0;
  for(int a=0;a<N;a++){ int b=pi[a]; if(b>a && pi[b]==a) cnt++; }
  return cnt;
}
static void compute_all(void){
  total=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){ TT[r][s]=paircount(r,s); total+=TT[r][s]; }
}
static int chg[N],nch,mark[N];
static void clearchg(void){ for(int i=0;i<nch;i++) mark[chg[i]]=0; nch=0; }
static void addchg(int r){ if(!mark[r]){ mark[r]=1; chg[nch++]=r; } }
static void recompute(void){
  for(int i=0;i<nch;i++){
    int r=chg[i];
    for(int s=0;s<N;s++) if(s!=r){
      if(s>r){ int v=paircount(r,s); total+=v-TT[r][s]; TT[r][s]=v; }
      else if(!mark[s]){ int v=paircount(s,r); total+=v-TT[s][r]; TT[s][r]=v; }
    }
  }
}

/* ---------- moves (all involutions) ---------- */
static void rowcycle(int r1,int r2,int c0){
  int cyc[N],k=0,c=c0;
  do{ cyc[k++]=c; int sym=L[r1][c]; int nc=0; while(L[r2][nc]!=sym) nc++; c=nc; }while(c!=c0 && k<N);
  for(int i=0;i<k;i++){ int cc=cyc[i]; int tmp=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=tmp; }
  addchg(r1); addchg(r2);
}
static void colcycle(int c1,int c2,int r0){
  int cyc[N],k=0,r=r0;
  do{ cyc[k++]=r; int sym=L[r][c1]; int nr=0; while(L[nr][c2]!=sym) nr++; r=nr; }while(r!=r0 && k<N);
  for(int i=0;i<k;i++){ int rr=cyc[i]; int tmp=L[rr][c1]; L[rr][c1]=L[rr][c2]; L[rr][c2]=tmp; addchg(rr); }
}
static void symcycle(int a,int b,int r0){
  int cyc[N],k=0,r=r0;
  do{ cyc[k++]=r; int ca=0; while(L[r][ca]!=a) ca++; int nr=0; while(L[nr][ca]!=b) nr++; r=nr; }while(r!=r0 && k<N);
  for(int i=0;i<k;i++){ int rr=cyc[i]; int ca=0,cb=0; while(L[rr][ca]!=a)ca++; while(L[rr][cb]!=b)cb++;
    L[rr][ca]=b; L[rr][cb]=a; addchg(rr); }
}

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){ for(int c=0;c<N;c++){ if(c) fprintf(f," "); fprintf(f,"%d",L[r][c]); } fprintf(f,"\n"); }
  fclose(f);
}
static int load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return 0;
  for(int r=0;r<N;r++)for(int c=0;c<N;c++) if(fscanf(f,"%d",&L[r][c])!=1){ fclose(f); return 0; }
  fclose(f); return 1;
}
static void build(int kind){
  int idx[N][N];
  for(int r=0;r<N;r++)for(int c=0;c<N;c++) idx[r][c]=0;
  if(kind==0){ /* cyclic Z20 */
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) L[r][c]=(r+c)%N;
  } else if(kind==1){ /* D_10 : (i,j)*(k,l) = (i + (-1)^j k mod 10, j+l mod 2) */
    for(int i=0;i<10;i++)for(int j=0;j<2;j++)for(int k=0;k<10;k++)for(int l=0;l<2;l++){
      int s=(i + ((j==0)? k : (10-k)%10))%10; int t2=(j+l)%2;
      L[i*2+j][k*2+l]=s*2+t2;
    }
  } else if(kind==2){ /* Z2 x Z10 : (a,i)+(b,j) */
    for(int a=0;a<2;a++)for(int i=0;i<10;i++)for(int b=0;b<2;b++)for(int j=0;j<10;j++)
      L[a*10+i][b*10+j]=((a+b)%2)*10 + ((i+j)%10);
  } else if(kind==3){ /* Z2^2 x Z5 */
    for(int a=0;a<4;a++)for(int i=0;i<5;i++)for(int b=0;b<4;b++)for(int j=0;j<5;j++)
      L[a*5+i][b*5+j]=((a^b))*5 + ((i+j)%5);
  } else if(kind==4){ /* Dic_5-like: dicyclic group of order 20 */
    /* elements: a^i (i in Z10), a^i b (i in Z10); b a^i b = a^{-i}, b^2=a^5 */
    /* encode: 0..9 -> a^i ; 10..19 -> a^i b */
    int mult(int x,int y,int*res);
    /* brute force multiplication */
    for(int x=0;x<N;x++)for(int y=0;y<N;y++){
      int xa=x%10, xb=(x>=10);
      int ya=y%10, yb=(y>=10);
      /* x = a^xa * b^xb ; y = a^ya * b^yb ; b*a^k = a^{-k}*b */
      int pa=xa, pb=xb;
      /* multiply by y = a^ya b^yb */
      /* first by a^ya : a^pa b^pb a^ya = a^(pa + ((-1)^pb) ya) b^pb */
      pa=(pa + ((pb? (10-ya)%10 : ya)))%10;
      pb=pb^yb;
      /* now multiply by b^yb : (a^pa b^pb) b^yb ; if pb==0 and yb==1 -> a^pa b ; if pb==1 and yb==1 -> a^pa b^2 = a^pa a^5 = a^(pa+5) */
      if(yb==1 && pb==1){ pa=(pa+5)%10; pb=0; }
      L[x][y]= pa + (pb?10:0);
    }
  } else { /* random-ish: cyclic then many random moves */
    for(int r=0;r<N;r++)for(int c=0;c<N;c++) L[r][c]=(r+c)%N;
    compute_all();
    for(int it=0; it<3000; it++){
      int k=rnd(3);
      clearchg();
      int p1,p2,p3;
      if(k==0){ p1=rnd(N); p2=rnd(N); while(p2==p1) p2=rnd(N); p3=rnd(N); rowcycle(p1,p2,p3); }
      else if(k==1){ p1=rnd(N); p2=rnd(N); while(p2==p1) p2=rnd(N); p3=rnd(N); colcycle(p1,p2,p3); }
      else { p1=rnd(N); p2=rnd(N); while(p2==p1) p2=rnd(N); p3=rnd(N); symcycle(p1,p2,p3); }
      recompute();
    }
  }
}

int main(int argc,char**argv){
  /* usage: search startkind seed iters T0 T1 outfile [infile] */
  int startkind=atoi(argv[1]);
  rs = (unsigned long long)atoll(argv[2])*2654435761ULL + 88172645463325252ULL;
  if(!rs) rs=12345;
  long iters=atol(argv[3]);
  double T0=atof(argv[4]), T1=atof(argv[5]);
  const char*out=argv[6];
  if(argc>7){ if(!load(argv[7])){ fprintf(stderr,"load fail\n"); return 1; } }
  else build(startkind);
  compute_all();
  long best=total;
  fprintf(stderr,"start %ld\n",total);
  save(out);
  for(long it=0; it<iters; it++){
    double T = T0*pow(T1/T0,(double)it/(double)iters);
    int k=rnd(10);
    int p1,p2,p3,type;
    long old=total;
    clearchg();
    if(k<4){ type=0; p1=rnd(N); p2=rnd(N); while(p2==p1) p2=rnd(N); p3=rnd(N); rowcycle(p1,p2,p3); }
    else if(k<8){ type=1; p1=rnd(N); p2=rnd(N); while(p2==p1) p2=rnd(N); p3=rnd(N); colcycle(p1,p2,p3); }
    else { type=2; p1=rnd(N); p2=rnd(N); while(p2==p1) p2=rnd(N); p3=rnd(N); symcycle(p1,p2,p3); }
    recompute();
    long delta=total-old;
    int acc = (delta>=0);
    if(!acc){ double u=(double)(xr()>>11)/9007199254740992.0; if(u < exp((double)delta/T)) acc=1; }
    if(!acc){
      clearchg();
      if(type==0) rowcycle(p1,p2,p3); else if(type==1) colcycle(p1,p2,p3); else symcycle(p1,p2,p3);
      recompute();
    } else {
      if(total>best){ best=total; save(out); }
    }
  }
  fprintf(stderr,"best %ld\n",best);
  return 0;
}

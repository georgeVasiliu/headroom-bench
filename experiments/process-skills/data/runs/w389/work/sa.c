#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

static int A[N][N], pos[N][N], cpos[N][N];
static int ps[N][N];
static int total;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd() % (unsigned)m); }

static int piv[N], seen[N], stamp=1;
static inline int pairscore(int r1, int r2){
  int c,cnt=0;
  int *P=pos[r2], *R=A[r1];
  for(c=0;c<N;c++) piv[c]=P[R[c]];
  stamp++;
  for(c=0;c<N;c++) if(seen[c]!=stamp){int x=c,len=0; while(seen[x]!=stamp){seen[x]=stamp;x=piv[x];len++;} if(len==2)cnt++;}
  return cnt;
}
static void rebuild(void){
  int r,c;
  for(r=0;r<N;r++) for(c=0;c<N;c++){ pos[r][A[r][c]]=c; cpos[c][A[r][c]]=r; }
  total=0;
  for(r=0;r<N;r++) for(c=r+1;c<N;c++){ int v=pairscore(r,c); ps[r][c]=ps[c][r]=v; total+=v; }
}
static void transpose(void){
  int i,j;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){ int t=A[i][j]; A[i][j]=A[j][i]; A[j][i]=t; }
  rebuild();
}

static int cyc[N][N], clen[N], ncyc;
static int chg[N];
static int lastnch;
static int nv1[N], nv2[N];

static int doRowMove(int r1,int r2,int mode){
  int c,k,i;
  for(c=0;c<N;c++) piv[c]=pos[r2][A[r1][c]];
  stamp++;
  ncyc=0;
  for(c=0;c<N;c++) if(seen[c]!=stamp){ int x=c,kk=0; while(seen[x]!=stamp){seen[x]=stamp; cyc[ncyc][kk++]=x; x=piv[x];} clen[ncyc]=kk; ncyc++; }
  unsigned mask;
  if(mode==0) mask=(unsigned)rnd();
  else if(mode==1) mask=1u<<rndint(ncyc);
  else if(mode==2) mask=(ncyc>=32)?0xffffffffu:((1u<<ncyc)-1);
  else { int a=rndint(ncyc),b=rndint(ncyc); mask=(1u<<a)|(1u<<b); }
  mask &= ((ncyc>=32)?0xffffffffu:((1u<<ncyc)-1));
  if(!mask) mask=1u<<rndint(ncyc);
  int nch=0;
  for(k=0;k<ncyc;k++) if(mask>>k&1){
    for(i=0;i<clen[k];i++){ int cc=cyc[k][i]; int s1=A[r1][cc], s2=A[r2][cc];
      A[r1][cc]=s2; A[r2][cc]=s1; pos[r1][s2]=cc; pos[r2][s1]=cc; cpos[cc][s1]=r2; cpos[cc][s2]=r1;
      chg[nch++]=cc; }
  }
  return nch;
}
static inline void undoMove(int r1,int r2,int nch){
  int i;
  for(i=0;i<nch;i++){ int cc=chg[i]; int s1=A[r1][cc], s2=A[r2][cc];
    A[r1][cc]=s2; A[r2][cc]=s1; pos[r1][s2]=cc; pos[r2][s1]=cc; cpos[cc][s1]=r2; cpos[cc][s2]=r1; }
}
static int tryRowMove(int r1,int r2,int mode){
  lastnch=doRowMove(r1,r2,mode);
  int x,delta=0;
  for(x=0;x<N;x++){ if(x!=r1){ int v=pairscore(r1,x); nv1[x]=v; delta+=v-ps[r1][x]; } }
  for(x=0;x<N;x++){ if(x!=r2){ int v=pairscore(r2,x); nv2[x]=v; delta+=v-ps[r2][x]; } }
  return delta;
}
static void commitMove(int r1,int r2){
  int x;
  for(x=0;x<N;x++){ if(x!=r1){ ps[r1][x]=ps[x][r1]=nv1[x]; } }
  for(x=0;x<N;x++){ if(x!=r2){ ps[r2][x]=ps[x][r2]=nv2[x]; } }
}

static void initZ(void){
  int g,i,h,j;
  for(g=0;g<5;g++)for(i=0;i<4;i++)for(h=0;h<5;h++)for(j=0;j<4;j++)
    A[g*4+i][h*4+j]=((g+h)%5)*4 + (i^j);
  rebuild();
}
static void randperm(int *p,int n){ int i; for(i=0;i<n;i++)p[i]=i; for(i=n-1;i>0;i--){int j=rndint(i+1); int t=p[i];p[i]=p[j];p[j]=t;} }
static void isotopyRandomize(void){
  int rp[N],cp[N],sp[N],i,j; int B[N][N];
  randperm(rp,N); randperm(cp,N); randperm(sp,N);
  for(i=0;i<N;i++)for(j=0;j<N;j++) B[rp[i]][cp[j]]=sp[A[i][j]];
  memcpy(A,B,sizeof A); rebuild();
}
static int readSquare(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f)return 0; int i,j;
  for(i=0;i<N;i++)for(j=0;j<N;j++) if(fscanf(f,"%d",&A[i][j])!=1){fclose(f);return 0;}
  fclose(f); rebuild(); return 1;
}
static void writeSquare(const char*fn){
  FILE*f=fopen(fn,"w"); int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ if(j)fputc(' ',f); fprintf(f,"%d",A[i][j]); } fputc('\n',f); }
  fclose(f);
}
static int saveA[N][N];
static void saveBest(void){ memcpy(saveA,A,sizeof A); }
static void restoreBest(void){ memcpy(A,saveA,sizeof A); rebuild(); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  double tl = (argc>1)?atof(argv[1]):10.0;
  if(argc>2) rs = (unsigned long long)strtoull(argv[2],0,10)*2654435761ULL+12345ULL;
  const char* out = (argc>3)?argv[3]:"best.txt";
  int haveInit=0;
  if(argc>5) haveInit=readSquare(argv[5]);
  int mode = (argc>4)?atoi(argv[4]):0;
  if(!haveInit) initZ();
  int best=total; saveBest(); writeSquare(out);
  double t0=now();
  long long iters=0;
  int chunkBest=total;
  double T=1.3;
  if(mode==1){
    enum{L=4000};
    static int hist[L];
    int i; for(i=0;i<L;i++) hist[i]=total;
    int fails=0;
    while(now()-t0 < tl){
      int r1=rndint(N), r2=rndint(N);
      if(r1==r2) continue;
      int mm = (rnd()%100<5)?1:0;
      int d=tryRowMove(r1,r2,mm);
      int nt=total+d;
      int v=hist[iters%L];
      if(nt>=v){ commitMove(r1,r2); total=nt; if(nt>hist[iters%L]) hist[iters%L]=nt; }
      else { undoMove(r1,r2,lastnch); fails++; }
      iters++;
      if(total>best){ best=total; saveBest(); writeSquare(out); }
      if((iters%20000)==0){ transpose(); }
      if(fails>6000000){ int j; for(j=0;j<L;j++) hist[j]=total; fails=0; }
    }
  } else {
    while(now()-t0 < tl){
      long long cl = 150000, q;
      for(q=0;q<cl;q++){
        double frac=(double)q/cl;
        T = 1.25*pow(0.05/1.25,frac);
        int mm = (rnd()%100<6)?1:0;
        int r1=rndint(N), r2=rndint(N);
        if(r1==r2) continue;
        int d=tryRowMove(r1,r2,mm);
        int acc = (d>=0);
        if(!acc){ double p=exp((double)d/T); if((double)(rnd()%1000000)/1000000.0 < p) acc=1; }
        if(acc){ commitMove(r1,r2); total+=d; }
        else { undoMove(r1,r2,lastnch); }
        iters++;
        if(total>chunkBest){ chunkBest=total; }
        if(total>best){ best=total; saveBest(); writeSquare(out); }
        if((iters%20000)==0){ transpose(); }
      }
      restoreBest();
      chunkBest=best;
    }
  }
  printf("best %d  iters %lld\n",best,iters);
  writeSquare(out);
  return 0;
}

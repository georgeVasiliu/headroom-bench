#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

static int n=20;
static int L[20][20];
static int rp[20][20];
static int total;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)(rnd()%(unsigned long long)m); }

static int paircount(int r1,int r2){
  int perm[20];
  for(int c=0;c<n;c++) perm[L[r1][c]]=L[r2][c];
  int cnt=0;
  for(int i=0;i<n;i++) if(perm[i]>i&&perm[perm[i]]==i) cnt++;
  return cnt;
}
static void full(void){
  total=0;
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){ rp[i][j]=paircount(i,j); total+=rp[i][j]; }
}
static void updpair(int x,int y){
  int a=x<y?x:y,b=x<y?y:x;
  total-=rp[a][b]; rp[a][b]=paircount(a,b); total+=rp[a][b];
}
static void updrows(int r1,int r2){
  for(int x=0;x<n;x++){ if(x==r1||x==r2) continue; updpair(x,r1); updpair(x,r2); }
  updpair(r1,r2);
}

/* ---- moves ---- */
static int cyc[20];
static void rowmove(int r1,int r2,int c0){
  int nc=0,c=c0;
  do{ cyc[nc++]=c; int s=L[r2][c]; int cc=0; while(L[r1][cc]!=s)cc++; c=cc; }while(c!=c0);
  for(int i=0;i<nc;i++){ int cc=cyc[i]; int t=L[r1][cc]; L[r1][cc]=L[r2][cc]; L[r2][cc]=t; }
}
static void colmove(int c1,int c2,int r0){
  int nc=0,r=r0;
  do{ cyc[nc++]=r; int s=L[r][c2]; int rr=0; while(L[rr][c1]!=s)rr++; r=rr; }while(r!=r0);
  for(int i=0;i<nc;i++){ int rr=cyc[i]; int t=L[rr][c1]; L[rr][c1]=L[rr][c2]; L[rr][c2]=t; }
}
static void symmove(int s1,int s2){
  int r0=rndint(n), c0=0;
  while(L[r0][c0]!=s1)c0++;
  int nr=0; int rows[40],cols[40];
  int r=r0,c=c0;
  while(1){
    rows[nr]=r; cols[nr]=c; nr++;
    int rr=0; while(L[rr][c]!=s2)rr++;
    rows[nr]=rr; cols[nr]=c; nr++;
    int cc=0; while(L[rr][cc]!=s1)cc++;
    if(rr==r0&&cc==c0) break;
    r=rr; c=cc;
  }
  for(int i=0;i<nr;i++){ int *p=&L[rows[i]][cols[i]]; *p = (*p==s1)? s2 : s1; }
}
static void flip(int r1,int r2,int c1,int c2){
  int t=L[r1][c1]; L[r1][c1]=L[r1][c2]; L[r1][c2]=t;
  t=L[r2][c1]; L[r2][c1]=L[r2][c2]; L[r2][c2]=t;
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<n;r++){ for(int c=0;c<n;c++){ if(c)fputc(' ',f); fprintf(f,"%d",L[r][c]); } fputc('\n',f); }
  fclose(f);
}
static int load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return -1;
  for(int r=0;r<n;r++) for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1){fclose(f);return -1;}
  fclose(f); return 0;
}
static void init_dihedral(void){
  int m=n/2;
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){
    int A=a<m?0:1, i=a%m, B=b<m?0:1, j=b%m, k;
    if(A==0&&B==0) k=(i+j)%m;
    else if(A==0&&B==1) k=(i+j)%m;
    else k=((i-j)%m+m)%m;
    L[a][b] = (A==0&&B==0)||(A==1&&B==1) ? k : m+k;
  }
}
static void init_cyclic(void){ for(int r=0;r<n;r++)for(int c=0;c<n;c++)L[r][c]=(r+c)%n; }
static void randomise(long steps){
  for(long s=0;s<steps;s++){
    int t=rndint(3),a=rndint(n),b=rndint(n),c=rndint(n);
    while(b==a)b=rndint(n);
    if(t==0) rowmove(a,b,c); else if(t==1) colmove(a,b,c); else symmove(a,b);
  }
}

int main(int argc,char**argv){
  n=atoi(argv[1]); int mode=atoi(argv[2]);
  double tlimit=atof(argv[3]);
  rs=strtoull(argv[4],0,10)*2654435761ULL+12345;
  const char*out=argv[5];
  if(mode==0) init_dihedral();
  else if(mode==1) init_cyclic();
  else if(mode==2){ init_cyclic(); randomise(20000L*n); }
  else if(mode==3){ if(load(argv[6])){printf("load fail\n");return 1;} }
  else if(mode==4){ init_dihedral(); randomise(50L); }
  double t0=now();
  full();
  int cur=total, best=cur;
  save(out);
  long iters=0,acc=0;
  double temp0=2.0, temp1=0.05;
  while(1){
    double el=now()-t0; if(el>tlimit) break;
    double T=temp0*pow(temp1/temp0, el/tlimit);
    int t=rndint(100);
    int r1=rndint(n),r2=rndint(n); while(r2==r1)r2=rndint(n);
    int c1=0,c2=0;
    if(t<50){
      /* intercalate flip */
      int perm[20]; for(int c=0;c<n;c++) perm[L[r1][c]]=L[r2][c];
      int cand[20],nc=0;
      for(int i=0;i<n;i++) if(perm[i]>i&&perm[perm[i]]==i) cand[nc++]=i;
      if(nc==0) continue;
      int a=cand[rndint(nc)], b=perm[a];
      int pa=0,pb=0; for(int c=0;c<n;c++){ if(L[r1][c]==a)pa=c; if(L[r1][c]==b)pb=c; }
      c1=pa;c2=pb;
      flip(r1,r2,c1,c2);
      updrows(r1,r2);
    } else if(t<80){
      int c=rndint(n); c1=c;
      rowmove(r1,r2,c);
      updrows(r1,r2);
    } else if(t<92){
      int r=rndint(n); c1=r;
      colmove(r1,r2,r);
      full();
    } else {
      symmove(r1,r2);
      full();
    }
    iters++;
    int d=total-cur;
    if(d>=0 || (double)(rnd()%1000000ULL)/1e6 < exp(d/T)){
      cur=total; acc++;
      if(cur>best){ best=cur; save(out); }
    } else {
      /* undo */
      if(t<50) flip(r1,r2,c1,c2);
      else if(t<80) rowmove(r1,r2,c1);
      else if(t<92) colmove(r1,r2,c1);
      else symmove(r1,r2);
      full();
    }
  }
  printf("n=%d mode=%d best=%d iters=%ld acc=%ld t=%.1f\n",n,mode,best,iters,acc,now()-t0);
  return 0;
}

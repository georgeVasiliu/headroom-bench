#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 20

static int L[N][N];
static int cnt[N][N];
static long long total;
static unsigned long long rng;
static inline unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng; }
static inline int rnd(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double drnd(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static int paircount(const int *a, const int *b){
  int inv[N], perm[N], c2=0, s, c;
  for(c=0;c<N;c++) inv[a[c]]=c;
  for(s=0;s<N;s++) perm[s]=b[inv[s]];
  for(s=0;s<N;s++) if(perm[s]>s && perm[perm[s]]==s) c2++;
  return c2;
}
static void fullrecount(void){ int i,j; total=0;
  for(i=0;i<N;i++) for(j=i+1;j<N;j++){cnt[i][j]=paircount(L[i],L[j]); total+=cnt[i][j];} }

static long long recompute_touch(int i,int j){
  long long t=0; int k;
  for(k=0;k<N;k++){
    if(k==i||k==j) continue;
    int a,b;
    if(k<i){a=k;b=i;} else {a=i;b=k;}
    t -= cnt[a][b]; cnt[a][b]=paircount(L[a],L[b]); t += cnt[a][b];
    if(k<j){a=k;b=j;} else {a=j;b=k;}
    t -= cnt[a][b]; cnt[a][b]=paircount(L[a],L[b]); t += cnt[a][b];
  }
  { int a=i,b=j; if(a>b){a=j;b=i;}
    t -= cnt[a][b]; cnt[a][b]=paircount(L[a],L[b]); t += cnt[a][b]; }
  return t;
}

/* one trade move: rows i,j, union of cycles of pi. returns columns used (ncols) */
static int do_move(int i,int j,int include2,int *cols){
  int inv[N], perm[N], s,c;
  for(c=0;c<N;c++) inv[L[i][c]]=c;
  for(s=0;s<N;s++) perm[s]=L[j][inv[s]];
  int seen[N]; memset(seen,0,sizeof(seen));
  int cycOf[N], cycLen[N], cycStart[N], ncyc=0;
  for(s=0;s<N;s++) if(!seen[s]){
    int len=0,t=s;
    do{ seen[t]=1; cycOf[t]=ncyc; len++; t=perm[t]; } while(t!=s);
    cycStart[ncyc]=s; cycLen[ncyc]=len; ncyc++;
  }
  int chosen[N]; memset(chosen,0,sizeof(chosen));
  int any=0,k;
  for(k=0;k<ncyc;k++){
    int len=cycLen[k];
    if(len==1) continue;
    if(len==2 && !include2) continue;
    if(rnd(2)){ chosen[k]=1; any=1; }
  }
  if(!any){
    int elig[N],ne=0;
    for(k=0;k<ncyc;k++){ if(cycLen[k]>=3 || (include2&&cycLen[k]==2)) elig[ne++]=k; }
    if(ne==0) return 0;
    chosen[elig[rnd(ne)]]=1;
  }
  int ncols=0;
  for(s=0;s<N;s++) if(chosen[cycOf[s]]) cols[ncols++]=inv[s];
  for(k=0;k<ncols;k++){ c=cols[k]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
  return ncols;
}

static void write_solution(const char *path,int M[N][N]){
  FILE *f=fopen(path,"w");
  int i,j;
  for(i=0;i<N;i++){ for(j=0;j<N;j++){ if(j) fputc(' ',f); fprintf(f,"%d",M[i][j]); } fputc('\n',f); }
  fclose(f);
}

static int bestL[N][N];
static long long besttotal;

static void save_best(const char *path){
  int i,j; for(i=0;i<N;i++) for(j=0;j<N;j++) bestL[i][j]=L[i][j];
  besttotal=total; write_solution(path,L);
}

/* ---------- seeds ---------- */
static void seed_dihedral(void){
  /* elements (a,i) = r^i s^a ; (a,i)(b,j) = (a^b, i + (-1)^a j) */
  int el[N][2], idx[2][10], k=0,a,i,j;
  for(a=0;a<2;a++) for(i=0;i<10;i++){ el[k][0]=a; el[k][1]=i; idx[a][i]=k; k++; }
  for(i=0;i<N;i++) for(j=0;j<N;j++){
    int a1=el[i][0],i1=el[i][1],b=el[j][0],j1=el[j][1];
    int aa=a1^b; int ii=((i1 + ((a1==0)?j1:-j1))%10+10)%10;
    L[i][j]=idx[aa][ii];
  }
}
static void seed_group_abelian(int m2,int m5,int which){
  /* rows (a,b) in Z_m2 x Z_m5 ; use cyclic index a*m5+b */
  int i,j; (void)which;
  for(i=0;i<N;i++) for(j=0;j<N;j++){
    int a1=i/m5,b1=i%m5,a2=j/m5,b2=j%m5;
    int aa=(a1+a2)%m2, bb=(b1+b2)%m5;
    L[i][j]=aa*m5+bb;
  }
}
static void seed_random(void){
  int i,j,c,r;
  for(i=0;i<N;i++) for(j=0;j<N;j++) L[i][j]=(i+j)%N;
  /* random trades to randomise */
  int cols[N];
  for(int it=0;it<4000;it++){
    int i1=rnd(N),j1=rnd(N); if(i1==j1) continue;
    int n=do_move(i1,j1,1,cols);
    (void)n;
  }
  /* random symbol perm */
  int p[N]; for(i=0;i<N;i++)p[i]=i;
  for(i=N-1;i>0;i--){ j=rnd(i+1); int t=p[i];p[i]=p[j];p[j]=t; }
  for(i=0;i<N;i++) for(j=0;j<N;j++) L[i][j]=p[L[i][j]];
  (void)c; (void)r;
}

static void transpose_square(void){
  int i,j; for(i=0;i<N;i++) for(j=i+1;j<N;j++){ int t=L[i][j]; L[i][j]=L[j][i]; L[j][i]=t; }
}

int main(int argc,char**argv){
  const char *out = (argc>1)?argv[1]:"/work/solution.txt";
  double tlimit = (argc>2)?atof(argv[2]):10.0;
  int seedmode = (argc>3)?atoi(argv[3]):0;
  unsigned long long sd = (argc>4)?strtoull(argv[4],0,10):12345ULL;
  rng = sd*6364136223846793005ULL + 1442695040888963407ULL; if(!rng) rng=1;
  for(int q=0;q<10;q++) xr();

  clock_t t0=clock();
  if(seedmode==0) seed_dihedral();
  else if(seedmode==1) seed_group_abelian(2,10,0); /* Z2 x Z10 */
  else if(seedmode==2) seed_group_abelian(4,5,0);  /* Z4 x Z5 */
  else if(seedmode==3) seed_random();
  else seed_dihedral();
  fullrecount();
  save_best(out);
  fprintf(stderr,"seed %d start total=%lld\n",seedmode,total);

  double T = 3.0;
  double Tend = 0.02;
  long long iters=0, acc=0;
  double lastbest=(double)total;
  int stag=0;
  int cols[N];
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    double frac = el/tlimit;
    double temp = T*pow(Tend/T,frac);
    /* random move */
    int i=rnd(N), j=rnd(N);
    if(i==j){ continue; }
    int inc2 = (rnd(4)==0);
    long long before=total;
    int n=do_move(i,j,inc2,cols);
    if(n==0) continue;
    long long t=recompute_touch(i,j);
    total += t;
    iters++;
    long long delta=total-before;
    int accept = (delta>=0);
    if(!accept){
      if(drnd() < exp((double)delta/temp)) accept=1;
    }
    if(accept){
      acc++;
      if(total>besttotal){
        save_best(out);
        if(total>lastbest){ lastbest=(double)total; stag=0; }
        fprintf(stderr,"iter %lld total=%lld t=%.1f\n",iters,total,el);
      }
    } else {
      /* undo */
      for(int k=0;k<n;k++){ int c=cols[k]; int tmp=L[i][c]; L[i][c]=L[j][c]; L[j][c]=tmp; }
      total=before;
      recompute_touch(i,j); /* restores cnt; total recomputed below */
      total=before;
    }
    stag++;
    if((iters&1023)==0 && rnd(3)==0){
      transpose_square(); fullrecount();
      if(total>besttotal) save_best(out);
    }
    if(stag>400000){
      /* restart from best with perturbation */
      int i2,j2; for(i2=0;i2<N;i2++) for(j2=0;j2<N;j2++) L[i2][j2]=bestL[i2][j2];
      fullrecount();
      int pert=30+rnd(80);
      for(int q=0;q<pert;q++){
        int a=rnd(N),b=rnd(N); if(a==b) continue;
        int nn=do_move(a,b,1,cols); if(!nn) continue;
        recompute_touch(a,b);
        /* accept blindly to perturb */
      }
      fullrecount();
      stag=0;
      fprintf(stderr,"restart total=%lld best=%lld\n",total,besttotal);
    }
  }
  fprintf(stderr,"done iters=%lld best=%lld\n",iters,besttotal);
  write_solution(out,bestL);
  return 0;
}
